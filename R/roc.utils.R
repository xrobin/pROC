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

# Helper functions for the ROC curves. These functions should not be called directly as they perform very specific tasks and do nearly no argument validity checks. Not documented in RD and not exported.

# Internal consistency check failed: save the data needed to reproduce it, and stop
roc_utils_bug <- function(msg, ...) {
  data <- list(..., sessionInfo = utils::sessionInfo())
  file <- tempfile("pROC_bug", fileext = ".RData")
  if (interactive()) {
    wd.file <- file.path(getwd(), basename(file))
    if (isTRUE(utils::askYesNo(sprintf("pROC hit an internal error. Save the data to reproduce it in %s, for a bug report?", wd.file)))) {
      file <- wd.file
    }
  }
  save(list = names(data), envir = list2env(data), file = file)
  stop(simpleError(sprintf(
    "pROC: %s. Data to reproduce it saved in %s. Please report this bug to <%s> (check the file for sensitive data before posting it).",
    msg, file, utils::packageDescription("pROC")$BugReports
  ), sys.call(-1)))
}

# Whether a roc (or smooth.roc) object was built from an ordered predictor.
# Checks every field that may carry the class so the answer is stable during
# construction (before original.predictor is assigned) and on finished objects.
roc_utils_is_ordered_roc <- function(roc) {
  is.ordered(roc$predictor) || is.ordered(roc$thresholds) ||
    is.ordered(roc$cases) || is.ordered(roc$controls) ||
    is.ordered(roc$original.predictor)
}

# Concatenate ordered predictors. On R >= 4.1, c() of ordered inputs
# stays ordered only when the level sets are identical; mismatched
# levels become an unordered factor with the union of the labels.
# DESCRIPTION still supports R >= 2.14, where c() dropped to integer
# codes, so the helper remains required on both sides.
# levels(x) and levels(y) must be identical (same labels, same order).
roc_utils_c_ordered <- function(...) {
  args <- list(...)
  if (length(args) == 0) {
    stop("Need at least one ordered vector")
  }
  if (!all(vapply(args, is.ordered, logical(1)))) {
    stop("Arguments to roc_utils_c_ordered must be ordered.")
  }
  lvls <- levels(args[[1]])
  for (x in args) {
    if (!identical(levels(x), lvls)) {
      stop("Levels of cases and controls differ.")
    }
  }
  # exclude = NULL: an NA level is a level like the others, as in base R
  ordered(unlist(lapply(args, as.character), use.names = FALSE), levels = lvls, exclude = NULL)
}

roc_utils_combine_predictor <- function(...) {
  args <- list(...)
  if (any(vapply(args, is.ordered, logical(1)))) {
    return(do.call(roc_utils_c_ordered, args))
  }
  unlist(args, recursive = FALSE, use.names = FALSE)
}

# Auto direction from typical control vs case values.
# Ordered data are compared by as.integer() rank so median() is defined when n is even;
# cases/controls themselves are not converted to numeric.
roc_utils_auto_direction <- function(controls, cases, weights.controls = NULL, weights.cases = NULL) {
  if (is.ordered(controls)) {
    controls <- as.integer(controls)
    cases <- as.integer(cases)
  }
  if (roc_utils_weighted_median(controls, weights.controls) <= roc_utils_weighted_median(cases, weights.cases)) "<" else ">"
}

# The median of x under observation weights: median(x) without weights or with equal
# weights
roc_utils_weighted_median <- function(x, weights = NULL) {
  if (is.null(weights)) {
    return(median(x))
  }
  o <- order(x)
  x <- x[o]
  cumulated <- cumsum(weights[o])
  half <- cumulated[length(x)] / 2
  # the middle of the values reaching and exceeding half the weight
  mean(x[c(match(TRUE, cumulated >= half), match(TRUE, cumulated > half))])
}

# Validates the observation weights of 'response' (roc, multiclass.roc) and
# returns them as double: integer sums overflow. The errors are those of
# the caller.
roc_utils_check_weights <- function(weights, response) {
  if (!is.numeric(weights) || length(weights) != length(response)) {
    stop(simpleError("'weights' must be a numeric vector of the same length as 'response'.", sys.call(-1)))
  }
  weights <- as.numeric(weights)
  if (any(weights < 0, na.rm = TRUE) || is.infinite(sum(weights, na.rm = TRUE))) {
    stop(simpleError("'weights' must be non-negative, with a finite sum.", sys.call(-1)))
  }
  weights
}

# Observation weights: the weights of the controls and of the cases of a curve or of
# a resample (roc_utils_resample()), NULL without weights
roc_utils_class_weights <- function(roc) {
  if (is.null(roc$weights)) {
    return(NULL)
  }
  list(
    controls = roc$weights[roc$response %in% roc$levels[1]],
    cases = roc$weights[roc$response %in% roc$levels[2]]
  )
}

# The number of controls and cases of a curve: with observation weights, their total
# weights
roc_utils_class_sizes <- function(roc) {
  if (is.null(roc$weights)) {
    c(controls = length(roc$controls), cases = length(roc$cases))
  } else {
    vapply(roc_utils_class_weights(roc), sum, numeric(1))
  }
}

# Whether the (weighted) numbers of true and false positives and negatives of
# a curve are whole numbers, that round() recovers exactly from se and sp
roc_utils_has_counts <- function(roc) {
  is.null(roc$weights) || all(roc$weights == round(roc$weights))
}

# The variance, covariance and tests need a curve with observations. Checks
# the second curve, and the first one too: with named arguments the generic
# can dispatch on the second.
roc_utils_stop_if_not_curve <- function(roc, arg) {
  if (!inherits(roc, c("roc", "smooth.roc"))) {
    stop(sprintf("'%s' must be an object of class 'roc' or 'smooth.roc'.", arg), call. = FALSE)
  }
}

# What has no weighted version
roc_utils_stop_if_weighted <- function(roc, what) {
  if (!is.null(roc$weights)) {
    stop(sprintf("%s is not supported for ROC curves with observation weights.", what), call. = FALSE)
  }
}

# sum(selected), or the total weight of the selected observations
roc_utils_weighted_count <- function(selected, weights = NULL) {
  if (is.null(weights)) sum(selected, na.rm = TRUE) else sum(weights[which(selected)])
}

# P-scale (predictor/cases/controls) rank is as.integer(x).
# T-scale (thresholds) rank is as.integer(x) - (direction == ">"),
# because ">" prepends "-Inf" at position 1.
roc_utils_threshold_rank <- function(threshold, direction) {
  as.integer(threshold) - (direction == ">")
}

# scale * count / total. With fractional weights and scale = 100 this is not
# always exactly 100 for count == total: the ends of the curve are set
# exactly.
roc_utils_weighted_rate <- function(count, total, scale) {
  rate <- scale * count / total
  rate[count == total] <- scale
  rate
}

roc_utils_sesp_from_ranks <- function(thr_i, ctrl_i, case_i, direction, scale = 1,
                                      weights.controls = NULL, weights.cases = NULL) {
  if (direction == ">") {
    tp <- roc_utils_weighted_count(case_i <= thr_i, weights.cases)
    tn <- roc_utils_weighted_count(ctrl_i > thr_i, weights.controls)
  } else if (direction == "<") {
    tp <- roc_utils_weighted_count(case_i >= thr_i, weights.cases)
    tn <- roc_utils_weighted_count(ctrl_i < thr_i, weights.controls)
  }
  if (is.null(weights.controls)) {
    c(sp = scale * tn / length(ctrl_i), se = scale * tp / length(case_i))
  } else {
    c(sp = scale * tn / sum(weights.controls), se = scale * tp / sum(weights.cases))
  }
}

roc_utils_c_thresholds <- function(...) {
  args <- list(...)
  if (any(vapply(args, is.ordered, logical(1)))) {
    lvls <- levels(args[[which(vapply(args, is.ordered, logical(1)))[1]]])
    ch <- unlist(lapply(args, as.character), use.names = FALSE)
    return(ordered(ch, levels = lvls))
  }
  unlist(args, recursive = FALSE, use.names = FALSE)
}

roc_utils_na_thresholds <- function(n, template) {
  if (is.ordered(template)) {
    ordered(rep(NA_character_, n), levels = levels(template))
  } else {
    rep(NA_real_, n)
  }
}

# The data.frames of coords(), built once with all their columns. data.frame()
# deparses every column and is most of the cost of a coords() call: list2DF()
# builds the same data.frame, unless a column (the threshold of a named or
# matrix 'x') gives row names or columns of its own, or must be recycled.
roc_utils_coords_df <- function(columns, check.names = TRUE) {
  plain <- vapply(columns, function(column) is.null(names(column)) && is.null(dim(column)), logical(1))
  if (all(plain) && length(unique(lengths(columns))) == 1) {
    return(list2DF(columns))
  }
  do.call(data.frame, c(columns, check.names = check.names, stringsAsFactors = FALSE))
}

roc_utils_coords_basic <- function(threshold, specificity, sensitivity) {
  roc_utils_coords_df(list(
    threshold = threshold,
    specificity = as.vector(specificity),
    sensitivity = as.vector(sensitivity)
  ))
}

# The thresholds, sensitivities (se) and specificities (sp) of the curve of
# 'controls' and 'cases', from one sort of the predictor.
# scale: 100 for percent curves. The rates are computed as scale * k / n, one
# rounding, so that a typed value such as 57.5 (23/40) matches the point it
# denotes, on percent as on fraction curves ((k / n) * 100 rounds twice).
# weights.controls, weights.cases: observation weights, which count each observation
# as its weight. The totals are the ends of the cumulated sums, so that the
# curve ends exactly on 0 and scale.
roc_utils_curve_points <- function(controls, cases, direction, scale = 1,
                                   weights.controls = NULL, weights.cases = NULL) {
  predictor <- roc_utils_combine_predictor(controls, cases)
  if (is.ordered(predictor)) {
    thresholds <- roc_utils_thresholds_ordered(predictor, direction)
    perfs <- roc_utils_perfs_all_ordered(thresholds, controls, cases, direction, scale, weights.controls, weights.cases)
    return(list(thresholds = thresholds, se = perfs$se, sp = perfs$sp))
  }
  # The vectors below are as long as the predictor: each is released as soon
  # as it is not needed
  decr <- direction == "<"
  predictor.order <- order(predictor, decreasing = decr)
  predictor <- predictor[predictor.order]
  case.sorted <- predictor.order > length(controls)
  weights.sorted <- if (!is.null(weights.controls)) c(weights.controls, weights.cases)[predictor.order]
  predictor.order <- NULL
  # One point per value of the predictor, after its last observation
  last <- !duplicated(predictor, fromLast = TRUE)
  unique.candidates <- predictor[last]
  predictor <- NULL
  if (is.null(weights.sorted)) {
    tp <- cumsum(case.sorted)
    ncases <- tp[length(tp)]
    ncontrols <- length(tp) - ncases
    tp <- tp[last]
    # the observations up to each point that are not cases
    fp <- which(last) - tp
  } else {
    tp <- cumsum(weights.sorted * case.sorted)
    fp <- cumsum(weights.sorted * !case.sorted)
    ncases <- tp[length(tp)]
    ncontrols <- fp[length(fp)]
    tp <- tp[last]
    fp <- fp[last]
  }
  case.sorted <- weights.sorted <- last <- NULL
  se <- c(0, roc_utils_weighted_rate(tp, ncases, scale))
  sp <- c(scale, roc_utils_weighted_rate(ncontrols - fp, ncontrols, scale))
  tp <- fp <- NULL
  if (decr) {
    se <- rev(se)
    sp <- rev(sp)
    unique.candidates <- rev(unique.candidates)
  }
  return(list(thresholds = roc_utils_thresholds_numeric(unique.candidates, direction), se = se, sp = sp))
}

# The se and sp of roc_utils_curve_points() for the deprecated roc$fun.sesp,
# which takes the thresholds of the curve
roc_utils_perfs_all <- function(thresholds, controls, cases, direction, scale = 1,
                                weights.controls = NULL, weights.cases = NULL) {
  if (is.ordered(thresholds) || is.ordered(cases) || is.ordered(controls)) {
    return(roc_utils_perfs_all_ordered(thresholds, controls, cases, direction, scale, weights.controls, weights.cases))
  }
  points <- roc_utils_curve_points(controls, cases, direction, scale, weights.controls, weights.cases)
  if (length(points$se) != length(thresholds)) {
    roc_utils_bug("fast algorithm computed an incorrect number of sensitivities and specificities", thresholds = thresholds, controls = controls, cases = cases, direction = direction)
  }
  return(points[c("se", "sp")])
}

roc_utils_perfs_all_ordered <- function(thresholds, controls, cases, direction, scale, weights.controls, weights.cases) {
  user_levels <- if (is.ordered(cases)) levels(cases) else levels(controls)
  expected <- if (direction == "<") c(user_levels, "Inf") else c("-Inf", user_levels)
  stopifnot(is.ordered(thresholds), identical(levels(thresholds), expected))
  case_i <- as.integer(cases)
  ctrl_i <- as.integer(controls)
  offset <- as.integer(direction == ">")
  thr_i <- as.integer(thresholds) - offset
  # The counts of roc_utils_sesp_from_ranks() at every threshold rank at once:
  # number of codes <= r at index r + 1, for r = 0, ..., nlevels (NAs not counted)
  nbins <- length(user_levels)
  # With weights, the total weight of these codes
  tabulate.weights <- function(codes, weights) {
    if (is.null(weights)) {
      return(tabulate(codes, nbins))
    }
    vapply(split(weights, factor(codes, seq_len(nbins))), sum, numeric(1), USE.NAMES = FALSE)
  }
  case_le <- c(0L, cumsum(tabulate.weights(case_i, weights.cases)))
  ctrl_le <- c(0L, cumsum(tabulate.weights(ctrl_i, weights.controls)))
  if (direction == ">") {
    tp <- case_le[thr_i + 1L] # case_i <= thr_i
    tn <- ctrl_le[nbins + 1L] - ctrl_le[thr_i + 1L] # ctrl_i > thr_i
  } else if (direction == "<") {
    tp <- case_le[nbins + 1L] - case_le[thr_i] # case_i >= thr_i
    tn <- ctrl_le[thr_i] # ctrl_i < thr_i
  }
  # The same expressions as roc_utils_sesp_from_ranks(): the same doubles
  # without weights
  if (is.null(weights.cases)) {
    return(list(se = scale * tp / length(case_i), sp = scale * tn / length(ctrl_i)))
  }
  return(list(
    se = roc_utils_weighted_rate(tp, case_le[nbins + 1L], scale),
    sp = roc_utils_weighted_rate(tn, ctrl_le[nbins + 1L], scale)
  ))
}

roc_utils_fun_sesp <- function(...) {
  roc_utils_deprecated("'roc$fun.sesp' is deprecated.")
  roc_utils_perfs_all(...)
}

# returns a vector with two elements, sensitivity and specificity, given the threshold at which to evaluate the performance, the values of controls and cases and the direction of the comparison, a character '>' or '<' as controls CMP cases
roc_utils_perfs <- function(threshold, controls, cases, direction, weights.controls = NULL, weights.cases = NULL) {
  if (is.ordered(cases) || is.ordered(controls) || is.ordered(threshold)) {
    return(roc_utils_perfs_ordered(threshold, controls, cases, direction))
  }
  if (!is.null(weights.controls)) {
    if (is.na(threshold)) {
      return(c(sp = NA_real_, se = NA_real_))
    }
    return(roc_utils_sesp_from_ranks(threshold, controls, cases, direction,
      weights.controls = weights.controls, weights.cases = weights.cases
    ))
  }
  if (direction == ">") {
    tp <- sum(cases <= threshold)
    tn <- sum(controls > threshold)
  } else if (direction == "<") {
    tp <- sum(cases >= threshold)
    tn <- sum(controls < threshold)
  }
  return(c(sp = tn / length(controls), se = tp / length(cases)))
}

roc_utils_perfs_ordered <- function(threshold, controls, cases, direction) {
  user_levels <- if (is.ordered(cases)) levels(cases) else levels(controls)
  expected <- if (direction == "<") c(user_levels, "Inf") else c("-Inf", user_levels)
  if (!is.ordered(threshold) || !identical(levels(threshold), expected) || length(threshold) != 1L) {
    stop("Invalid ordered threshold.")
  }
  roc_utils_sesp_from_ranks(
    roc_utils_threshold_rank(threshold, direction),
    as.integer(controls),
    as.integer(cases),
    direction
  )
}

# Evaluate roc_utils_perfs at each threshold without dropping ordered class.
roc_utils_perfs_each <- function(thresholds, controls, cases, direction, weights.controls = NULL, weights.cases = NULL) {
  nthr <- length(thresholds)
  out <- matrix(NA_real_, nrow = 2L, ncol = nthr)
  rownames(out) <- c("sp", "se")
  if (is.ordered(cases) || is.ordered(controls) || is.ordered(thresholds)) {
    user_levels <- if (is.ordered(cases)) levels(cases) else levels(controls)
    expected <- if (direction == "<") c(user_levels, "Inf") else c("-Inf", user_levels)
    stopifnot(is.ordered(thresholds), identical(levels(thresholds), expected))
    case_i <- as.integer(cases)
    ctrl_i <- as.integer(controls)
    offset <- as.integer(direction == ">")
    for (i in which(!is.na(thresholds))) { # a missing threshold stays NA
      out[, i] <- roc_utils_sesp_from_ranks(as.integer(thresholds[i]) - offset, ctrl_i, case_i, direction,
        weights.controls = weights.controls, weights.cases = weights.cases
      )
    }
  } else {
    for (i in seq_len(nthr)) {
      out[, i] <- roc_utils_perfs(thresholds[i],
        controls = controls, cases = cases, direction = direction,
        weights.controls = weights.controls, weights.cases = weights.cases
      )
    }
  }
  out
}

# as roc_utils_perfs, but for densities
roc_utils_perfs_dens <- function(threshold, x, dens.controls, dens.cases, direction) {
  if (direction == ">") {
    tp <- sum(dens.cases[x <= threshold])
    tn <- sum(dens.controls[x > threshold])
  } else if (direction == "<") {
    tp <- sum(dens.cases[x >= threshold])
    tn <- sum(dens.controls[x < threshold])
  }
  return(c(sp = tn / sum(dens.controls), se = tp / sum(dens.cases)))
}

# return the thresholds to evaluate in the ROC curve, given the 'predictor' values. Returns all unique values of 'predictor' plus 2 extreme values
roc_utils_thresholds <- function(predictor, direction) {
  if (is.ordered(predictor)) {
    return(roc_utils_thresholds_ordered(predictor, direction))
  }
  roc_utils_thresholds_numeric(sort(unique(predictor)), direction)
}

# The thresholds between 'unique.candidates', the sorted unique values of a
# numeric predictor
roc_utils_thresholds_numeric <- function(unique.candidates, direction) {
  lower <- c(-Inf, unique.candidates)
  upper <- c(unique.candidates, +Inf)
  thresholds <- (lower + upper) / 2
  # The sum of large values can overflow: halve them first
  large <- which(abs(thresholds) > 1e100)
  thresholds[large] <- lower[large] / 2 + upper[large] / 2
  # A threshold is between its two neighbours: it can only equal one of them
  if (any(ties <- is.finite(thresholds) & (thresholds == lower | thresholds == upper))) {
    # If we get here, some thresholds are identical to the predictor
    # This is caused by near numeric ties that caused the mean to equal
    # one of the candidate
    # We need to make sure we select the right threshold more carefully
    if (direction == ">") {
      # We have:
      # tp <- sum(cases <= threshold)
      # tn <- sum(controls > threshold)
      # We need to make sure the selected threshold
      # Corresponds to the lowest observation of the predictor
      for (tie.idx in which(ties)) {
        if (thresholds[tie.idx] == unique.candidates[tie.idx - 1]) {
          # We're already good, nothing to do
        } else if (thresholds[tie.idx] == unique.candidates[tie.idx]) {
          thresholds[tie.idx] <- unique.candidates[tie.idx - 1]
        }
      }
    } else if (direction == "<") {
      # We have:
      # tp <- sum(cases >= threshold)
      # tn <- sum(controls < threshold)
      # We need to make sure the selected threshold
      # Corresponds to the highest observation of the predictor
      for (tie.idx in which(ties)) {
        if (thresholds[tie.idx] == unique.candidates[tie.idx - 1]) {
          thresholds[tie.idx] <- unique.candidates[tie.idx]
        } else if (thresholds[tie.idx] == unique.candidates[tie.idx]) {
          # We're already good, nothing to do
        }
      }
    }
  }
  return(thresholds)
}

# Ordered thresholds are the defined levels plus one Inf sentinel.
# direction "<": c(levels, Inf); direction ">": c(-Inf, levels).
# An observation equal to the threshold is classified as positive
# (>= when direction is "<", <= when direction is ">").
roc_utils_thresholds_ordered <- function(predictor, direction) {
  user_levels <- levels(predictor)
  if (direction == "<") {
    if ("Inf" %in% user_levels || "+Inf" %in% user_levels) {
      stop("Predictor level 'Inf' collides with the Inf sentinel used for direction \"<\". Rename the level.")
    }
    thr_levels <- c(user_levels, "Inf")
  } else {
    if ("-Inf" %in% user_levels) {
      stop("Predictor level '-Inf' collides with the -Inf sentinel used for direction \">\". Rename the level.")
    }
    thr_levels <- c("-Inf", user_levels)
  }
  ordered(thr_levels, levels = thr_levels, exclude = NULL)
}

# Find the local maximas of the ROC curve, as a logical vector: the
# thresholds that, for some weighting of sensitivity against specificity, are
# strictly better than each of their neighbours. Exact, on the counts: sorted
# by tn increasing and tp decreasing, a point is a local maximum iff the cross
# product of its incoming and outgoing directions is negative. (1, 0) before
# the first point and (0, -1) after the last compare each end with its single
# neighbour. Duplicated points count once, keeping 1.19.1's label.
# Without counts (fractional observation weights, exact = FALSE): the same test on
# sp and se, in floating point.
# hull = TRUE: the vertices of the convex hull instead (Provost and Fawcett,
# 2001), strictly better than all the other points for some weighting. They
# are local maximas, so the hull is searched among those. Every threshold at
# a vertex is reported, as "best" reports every tied threshold.
roc_utils_max_thresholds_idx <- function(thresholds, sp, se, ncontrols, ncases, scale = 1, exact = TRUE, hull = FALSE) {
  if (!exact) {
    tn <- sp
    tp <- se
  } else {
    tn <- round(sp / scale * ncontrols)
    tp <- round(se / scale * ncases)
  }
  idx <- if (is.unsorted(sp)) rev(seq_along(sp)) else seq_along(sp)
  o <- idx[order(tn[idx], -tp[idx])]
  # Sorted: duplicated points are next to each other
  o <- o[c(TRUE, diff(tn[o]) != 0 | diff(tp[o]) != 0)]
  n <- length(o)
  dtn <- c(1, diff(tn[o]), 0)
  dtp <- c(0, diff(tp[o]), -1)
  o <- o[dtn[1:n] * dtp[2:(n + 1)] - dtp[1:n] * dtn[2:(n + 1)] < 0]
  if (hull) {
    o <- roc_utils_hull_idx(tn, tp, o)
    # The vertices have distinct tn
    vertex <- match(tn, tn[o])
    return(!is.na(vertex) & tp == tp[o][vertex])
  }
  return(seq_along(thresholds) %in% o)
}

# The points of o (sorted by tn increasing and tp decreasing, without
# duplicates, not empty) that are vertices of the convex hull: Andrew's monotone chain,
# dropping collinear points. The virtual first and last points stand for the
# directions (1, 0) and (0, -1) of roc_utils_max_thresholds_idx, so that each
# end is compared with the points at the same tp or tn.
roc_utils_hull_idx <- function(tn, tp, o) {
  x <- c(min(tn[o]) - 1, tn[o], max(tn[o]))
  y <- c(max(tp[o]), tp[o], min(tp[o]) - 1)
  chain <- integer(length(x))
  k <- 0
  for (i in seq_along(x)) {
    while (k >= 2 && (x[chain[k]] - x[chain[k - 1]]) * (y[i] - y[chain[k]]) -
      (y[chain[k]] - y[chain[k - 1]]) * (x[i] - x[chain[k]]) >= 0) {
      k <- k - 1
    }
    k <- k + 1
    chain[k] <- i
  }
  o[chain[2:(k - 1)] - 1]
}

# Add the interpolated points of Davis and Goadrich (2006) to the points of
# a curve: between two adjacent points A and B, one point at each whole
# number of true positives (TP_A + 1, TP_A + 2, ... from a point of the
# curve), with the true negatives (hence the false positives) changing
# linearly.
# Input: coords: the data.frame of roc_utils_coords_basic(), specificity
#        increasing. Its rows with a threshold are points of the empirical
#        curve (see 'exact' in roc_utils_calc_coords).
# Output: the same data.frame with the interpolated rows, threshold NA.
roc_utils_interpolate_tp <- function(roc, coords) {
  sizes <- roc_utils_class_sizes(roc)
  scale <- ifelse(roc$percent, 100, 1)
  exact <- !is.na(coords$threshold)
  tp <- coords$sensitivity / scale * sizes[["cases"]]
  tp[exact] <- round(tp[exact])
  tn <- coords$specificity / scale * sizes[["controls"]]
  tn[exact] <- round(tn[exact])

  # tp decreases along the rows: A is the row after B
  n <- length(tp)
  d.tp <- tp[-n] - tp[-1]
  n.new <- pmax(ceiling(tp[-n]) - floor(tp[-1]) - 1, 0, na.rm = TRUE)
  b <- rep(seq_len(n - 1), n.new)
  new.tp <- floor(tp[b + 1]) + sequence(n.new, from = n.new, by = -1)
  new <- roc_utils_coords_basic(
    roc_utils_na_thresholds(length(b), coords$threshold),
    scale * (tn[b + 1] + (new.tp - tp[b + 1]) * (tn[b] - tn[b + 1]) / d.tp[b]) / sizes[["controls"]],
    scale * new.tp / sizes[["cases"]]
  )
  coords <- rbind(coords, new)[order(c(seq_len(n), b + 0.5)), ]
  rownames(coords) <- NULL
  coords
}

# sort roc curve. Make sure specificities are increasing.
sort_roc <- function(roc) {
  if (is.unsorted(roc$specificities, na.rm = TRUE)) {
    roc$sensitivities <- rev(roc$sensitivities)
    roc$specificities <- rev(roc$specificities)
    roc$thresholds <- rev(roc$thresholds)
  }
  return(roc)
}

# sort smoothed roc curve. Make sure specificities are increasing.
sort_smooth_roc <- function(roc) {
  if (is.unsorted(roc$specificities, na.rm = TRUE)) {
    roc$sensitivities <- rev(roc$sensitivities)
    roc$specificities <- rev(roc$specificities)
  }
  return(roc)
}

# The list of valid coordinate arguments, without 'thresholds'
roc.utils.valid.coords <- c(
  "specificity", "sensitivity", "accuracy",
  "tn", "tp", "fn", "fp",
  "npv", "ppv", "fdr",
  "fpr", "tpr", "tnr", "fnr",
  "1-specificity", "1-sensitivity", "1-accuracy", "1-npv", "1-ppv",
  "precision", "recall", "lr_pos", "lr_neg",
  "youden", "closest.topleft",
  "precision.gain", "recall.gain",
  "rpp", "lift", "f1", "mcc", "dor"
)

# The specificity and the sensitivity under their other names among the
# coordinates (roc_utils_calc_coords)
roc_utils_is_specificity <- function(x) {
  x %in% c("specificity", "tnr")
}

roc_utils_is_sensitivity <- function(x) {
  x %in% c("sensitivity", "tpr", "recall")
}

# coords(best.method = ): "topleft" is an alias of "closest.topleft"
roc_utils_match_best_method <- function(best.method) {
  best.method <- match.arg(best.method[1], c("youden", "closest.topleft", "topleft"))
  if (best.method == "topleft") "closest.topleft" else best.method
}

# Arguments which can be returned by coords
# @param threshold: FALSE for smooth.roc where threshold isn't valid
# @param call: the call of the error, by default that of the caller
roc_utils_match_coords_ret_args <- function(x, threshold = TRUE, call = sys.call(-1)) {
  if (!is.character(x) || length(x) == 0) {
    stop(simpleError("'ret' must be a non-empty character vector.", call))
  }
  valid.ret.args <- roc.utils.valid.coords
  if (threshold) {
    valid.ret.args <- c("threshold", valid.ret.args)
  }

  if ("all" %in% x) {
    if (length(x) > 1) {
      stop("ret='all' can't be used with other 'ret' options.")
    }
    x <- valid.ret.args
  }
  x <- replace(x, x == "topleft", "closest.topleft")
  x <- replace(x, x == "t", "threshold")
  x <- replace(x, x == "npe", "1-npv")
  x <- replace(x, x == "ppe", "1-ppv")
  x <- replace(x, x == "precG", "precision.gain")
  x <- replace(x, x == "recG", "recall.gain")
  # match.arg(several.ok = TRUE) silently drops the elements that don't match
  unknown <- x[is.na(pmatch(x, valid.ret.args, duplicates.ok = TRUE))]
  if (length(unknown) > 0) {
    quoted <- paste0("'", unknown, "'", collapse = ", ")
    stop(simpleError(sprintf("Invalid or ambiguous coordinate(s) in 'ret': %s.", quoted), call))
  }
  matched <- match.arg(x, valid.ret.args, several.ok = TRUE)
  return(matched)
}

# Arguments which can be used as input for coords
# @param threshold: FALSE for smooth.roc where threshold isn't valid
roc_utils_match_coords_input_args <- function(x, threshold = TRUE) {
  valid.args <- roc.utils.valid.coords
  if (threshold) {
    valid.args <- c("threshold", valid.args)
  }
  x <- replace(x, x == "topleft", "closest.topleft")
  x <- replace(x, x == "t", "threshold")
  x <- replace(x, x == "npe", "1-npv")
  x <- replace(x, x == "ppe", "1-ppv")
  x <- replace(x, x == "precG", "precision.gain")
  x <- replace(x, x == "recG", "recall.gain")
  matched <- match.arg(x, valid.args, several.ok = FALSE)
  if (!coord.is.monotone[matched]) {
    stop(sprintf("Coordinate '%s' is not monotone and cannot be used as input.", matched))
  }
  return(matched)
}

# Compute the min/max for partial AUC
# ... with an auc
roc_utils_min_partial_auc_auc <- function(auc) {
  roc_utils_min_partial_auc(attr(auc, "partial.auc"), attr(auc, "percent"))
}

# ... with partial.auc/percent
roc_utils_min_partial_auc <- function(partial.auc, percent) {
  if (!identical(partial.auc, FALSE)) {
    min <- sum(ifelse(percent, 100, 1) - partial.auc) * abs(diff(partial.auc)) / 2 / ifelse(percent, 100, 1)
  } else {
    min <- 0.5 * ifelse(percent, 100, 1)
  }
  return(min)
}

roc_utils_max_partial_auc <- function(partial.auc, percent) {
  if (!identical(partial.auc, FALSE)) {
    max <- abs(diff(partial.auc))
  } else {
    max <- 1 * ifelse(percent, 100, 1)
  }
  return(max)
}

# Partial AUC window: which points of `x` lie in [partial.auc[2], partial.auc[1]].
# `x` is the coordinate along the partial.auc focus (specificities, or
# sensitivities if the focus is sensitivity). Exact comparison, no tolerance.
roc_utils_partial_auc_window <- function(x, partial.auc) {
  x <= partial.auc[1] & x >= partial.auc[2]
}

# Boundary point of a partial AUC window.
# Input: x, y: the curve, with x increasing (ties in x kept in the order pROC
#        walks the curve), already oriented for the partial.auc focus;
#        bound: one of the partial.auc limits.
# Output: NULL if `bound` is exactly the x of an existing point (nothing to
#         interpolate), otherwise list(x = bound, y = ...) where y is the
#         linear interpolation of the two points straddling `bound`
#         (NA if `bound` is outside the range of x).
roc_utils_interpolate_partial_auc_boundary <- function(x, y, bound) {
  if (bound %in% x) {
    return(NULL)
  }
  idx <- match(TRUE, x > bound)
  if (is.na(idx) || idx == 1L) {
    return(list(x = bound, y = NA_real_))
  }
  proportion <- (bound - x[idx - 1L]) / (x[idx] - x[idx - 1L])
  list(x = bound, y = y[idx - 1L] + proportion * (y[idx] - y[idx - 1L]))
}

# Input: roc object
# Output: boolean, true the curve reaches 100%/100%, false otherwise
roc_utils_is_perfect_curve <- function(roc) {
  best.point <- max(roc$sensitivities + roc$specificities) / ifelse(roc$percent, 100, 1)
  return(abs(best.point - 2) < tolerance_perfect_curve)
}

# roc() returns NA (NA values with na.rm = FALSE) or NaN (infinite predictor
# values) instead of a curve. The interfaces that build a curve with roc()
# check its result with this helper and return the NA/NaN unchanged.
# Input: the result of roc(); plot: whether the caller was asked to draw it
# Output: TRUE for a curve, FALSE (with a warning if plot = TRUE) otherwise
roc_utils_is_curve <- function(roc, plot = FALSE) {
  if (inherits(roc, c("roc", "smooth.roc"))) {
    return(TRUE)
  }
  if (plot) {
    warning(simpleWarning("Nothing plotted: roc() returned NA or NaN (NA values with na.rm = FALSE, or infinite predictor values).", call = sys.call(-1)))
  }
  FALSE
}

# Load package namespace 'pkg'.
# Input: package name
# Returns: TRUE upon success (or if the package was already loaded)
# Stops if the package can't be loaded
load.suggested.package <- function(pkg) {
  if (requireNamespace(pkg)) {
    return(TRUE)
  } else if (interactive()) {
    auto.install <- utils::askYesNo(sprintf("Package %s not available, do you want to install it now?", pkg))
    if (isTRUE(auto.install)) {
      utils::install.packages(pkg)
      if (requireNamespace(pkg)) {
        return(TRUE)
      } else {
        stop(sprintf("Installation of %s failed!", pkg))
      }
    }
  }
  stop(sprintf("Package '%s' not available.", pkg))
}


# Calculate coordinates
# @param roc: the roc curve, used to guess if data is in percent and number of cases and controls.
# @param best.weights: see coords
# @param ret: the coordinates to compute
# @return data.frame
# exact: TRUE for the rows that are points of an empirical curve (recycled).
# Their se and sp were built as scale * k / n (roc_utils_curve_points), so
# round() recovers the counts k exactly: it inverts that construction, it is
# not a tolerance. Never set it for interpolated or smoothed values, whose
# counts are not integers. Every other coordinate is then computed from the
# counts, with one rounding.
roc_utils_calc_coords <- function(roc, thr, se, sp, best.weights, exact = FALSE, ret) {
  sizes <- roc_utils_class_sizes(if (inherits(roc, "roc")) roc else attr(roc, "roc"))
  # A curve built from densities, or an average curve, has no observations
  # to count: what depends on the class sizes is NA, and the rates that do
  # not depend on the prevalence come from se and sp
  observed <- sum(sizes) > 0
  ncases <- if (observed) sizes[["cases"]] else NA_real_
  ncontrols <- if (observed) sizes[["controls"]] else NA_real_
  substr.percent <- ifelse(roc$percent, 100, 1)

  exact <- rep_len(exact & roc_utils_has_counts(roc), length(se))
  # divided first: the ends of the curve, at 0 and 'substr.percent', give
  # exactly 0 and all the cases or controls
  tp <- se / substr.percent * ncases
  tp[exact] <- round(tp[exact])
  fn <- ncases - tp
  tn <- sp / substr.percent * ncontrols
  tn[exact] <- round(tn[exact])
  fp <- ncontrols - tn
  # Only the coordinates of 'ret' are computed, each of them once
  delayedAssign("ppv", substr.percent * tp / (tp + fp))
  delayedAssign("fpr", if (observed) substr.percent * fp / ncontrols else substr.percent - sp)
  delayedAssign("fnr", if (observed) substr.percent * fn / ncases else substr.percent - se)
  delayedAssign("fdr", substr.percent * fp / (tp + fp))
  columns <- stats::setNames(vector("list", length(ret)), ret)
  for (i in seq_along(ret)) {
    columns[[i]] <- switch(ret[[i]],
      threshold = thr,
      tpr = ,
      recall = ,
      sensitivity = se,
      tnr = ,
      specificity = sp,
      accuracy = substr.percent * (tp + tn) / (ncases + ncontrols),
      tn = tn,
      tp = tp,
      fn = fn,
      fp = fp,
      npv = substr.percent * tn / (tn + fn),
      precision = ,
      ppv = ppv,
      "1-specificity" = ,
      fpr = fpr,
      "1-sensitivity" = ,
      fnr = fnr,
      "1-ppv" = ,
      fdr = fdr,
      "1-accuracy" = substr.percent * (fp + fn) / (ncases + ncontrols),
      "1-npv" = substr.percent * fn / (tn + fn),
      lr_pos = if (observed) tp * ncontrols / (fp * ncases) else se / fpr,
      lr_neg = if (observed) fn * ncontrols / (tn * ncases) else fnr / sp,
      youden = roc_utils_optim_crit(se, sp, substr.percent, best.weights, "youden"),
      closest.topleft = -roc_utils_optim_crit(se, sp, substr.percent, best.weights, "closest.topleft") / substr.percent,
      # Flach and Kull (2015), eq. 4: 1 - pi / (1 - pi) * fp / tp and
      # 1 - pi / (1 - pi) * fn / tp, with pi / (1 - pi) = ncases / ncontrols
      precision.gain = substr.percent * (tp * ncontrols - fp * ncases) / (tp * ncontrols),
      recall.gain = substr.percent * (tp * ncontrols - fn * ncases) / (tp * ncontrols),
      rpp = substr.percent * (tp + fp) / (ncases + ncontrols),
      lift = tp * (ncases + ncontrols) / (ncases * (tp + fp)),
      f1 = substr.percent * 2 * tp / (2 * tp + fp + fn),
      mcc = (tp * tn - fp * fn) / sqrt((tp + fp) * ncases * ncontrols * (tn + fn)),
      dor = if (observed) tp * tn / (fp * fn) else se * sp / (fpr * fnr)
    )
  }
  return(roc_utils_coords_df(columns, check.names = FALSE))
}

# Match arbitrary user-supplied thresholds to the threshold of the ROC curve.
# We need to be careful to assign x to the right thresholds around exact data point
# values. This means this function cannot look at the ROC thresholds themselves
# but must instead use the predictor values to assess the thresholds exactly.
# Returns the indices of the thresholds x, NA for a missing x.
# @param roc: the roc curve
# @param x: the threshold to determine indices
# @return integer vector of indices along roc$thresholds/roc$se/roc$sp.
roc_utils_thr_idx <- function(roc, x) {
  missing.x <- is.na(x)
  if (any(missing.x)) {
    # A missing threshold gives a NA row, as a missing value of any other input
    thr_idx <- rep(NA_integer_, length(x))
    thr_idx[!missing.x] <- roc_utils_thr_idx(roc, x[!missing.x])
    return(thr_idx)
  }
  if (roc_utils_is_ordered_roc(roc)) {
    return(roc_utils_thr_idx_ordered(roc, x))
  }
  cut_points <- sort(unique(roc$predictor))
  thr_idx <- rep(NA_integer_, length(x))
  if (roc$direction == "<") {
    cut_points <- c(cut_points, Inf)
    j <- 1
    o <- order(x)
    for (i in seq_along(x)) {
      t <- x[o[i]]
      while (cut_points[j] < t) {
        j <- j + 1
      }
      thr_idx[o[i]] <- j
    }
  } else {
    cut_points <- c(rev(cut_points), -Inf)
    j <- 1
    o <- order(x, decreasing = TRUE)
    for (i in seq_along(x)) {
      t <- x[o[i]]
      while (cut_points[j] > t) {
        j <- j + 1
      }
      thr_idx[o[i]] <- j
    }
  }
  return(thr_idx)
}

roc_utils_thr_idx_ordered <- function(roc, x) {
  ch <- as.character(x)
  x_pos <- match(ch, levels(roc$thresholds))
  if (anyNA(x_pos)) {
    unknown <- unique(ch[is.na(x_pos)])
    extra <- ""
    if (identical(unknown, "-Inf") && roc$direction == "<") {
      extra <- " Direction \"<\" uses the \"Inf\" sentinel."
    } else if (identical(unknown, "Inf") && roc$direction == ">") {
      extra <- " Direction \">\" uses the \"-Inf\" sentinel."
    }
    stop(sprintf("Unknown threshold level(s): %s.%s", paste(unknown, collapse = ", "), extra))
  }
  x_ranks <- x_pos - (roc$direction == ">")
  thr_ranks <- roc_utils_threshold_rank(roc$thresholds, roc$direction)
  matched <- match(x_ranks, thr_ranks)
  if (anyNA(matched)) {
    unknown <- unique(ch[is.na(matched)])
    stop(sprintf("Unknown threshold level(s): %s.", paste(unknown, collapse = ", ")))
  }
  return(matched)
}


# Whether x is a single non-missing number, to validate arguments.
# A logical counts as a number, as in base R arithmetic (and t.test(conf.level = TRUE))
roc_utils_is_single_number <- function(x) {
  (is.numeric(x) || is.logical(x)) && length(x) == 1 && !is.na(x)
}

# @param weights: see coords(best.weights=)
# @param arg: the name of the argument, for the error messages
roc_utils_check_best_weights <- function(weights, arg = "best.weights") {
  if (!is.numeric(weights) || length(weights) != 2) {
    stop(sprintf("'%s' must be a numeric vector of length 2", arg))
  }
  # A NA or zero cost gives a NA criterion
  if (!is.na(weights[1]) && weights[1] < 0) {
    stop(sprintf("cost ('%s[1]') must not be negative.", arg))
  }
  if (is.na(weights[2]) || weights[2] <= 0 || weights[2] >= 1) {
    stop(sprintf("prevalence ('%s[2]') must be in the interval ]0,1[.", arg))
  }
}

# Get optimal criteria Youden or Closest Topleft
# @param se, sp: the roc curve
# @param max: the maximum value, 1 or 100, based on percent. Namely ifelse(percent, 100, 1)
# @param weights: see coords(best.weights=)
# @param method: youden or closest.topleft coords(best.method=)
# @return numeric vector along roc$thresholds/roc$se/roc$sp.
roc_utils_optim_crit <- function(se, sp, max, weights, method) {
  r <- (1 - weights[2]) / (weights[1] * weights[2]) # r should be 1 by default

  if (method == "youden") {
    optim.crit <- se + r * sp
  } else if (method == "closest.topleft" || method == "topleft") {
    optim.crit <- -((max - se)^2 + r * (max - sp)^2)
  }
  return(optim.crit)
}

# The points of a curve in the range of its partial AUC, where coords()
# searches "best": all of them without a partial AUC, or with ignore = TRUE
# (coords(ignore.partial.auc = TRUE))
roc_utils_in_partial_auc <- function(roc, ignore = FALSE) {
  partial.auc <- if (is.null(roc$auc)) FALSE else attr(roc$auc, "partial.auc")
  if (ignore || identical(partial.auc, FALSE)) {
    return(rep(TRUE, length(roc$sensitivities)))
  }
  values <- if (attr(roc$auc, "partial.auc.focus") == "sensitivity") roc$sensitivities else roc$specificities
  roc_utils_partial_auc_window(values, partial.auc)
}

# The "best" of the points (se, sp) of a smoothed curve, given in the order of
# the curve: all those of largest criterion. A curve that
# has_fitted_parameters() is searched between its points too, around each
# local maximum of the criterion.
roc_utils_best_smoothed <- function(roc, se, sp, weights, method) {
  one <- if (roc$percent) 100 else 1
  crit <- roc_utils_optim_crit(se, sp, one, weights, method)
  top <- max(crit)
  best <- crit == top
  points <- list(se = se[best], sp = sp[best])
  if (!has_fitted_parameters(roc) || !all(is.finite(crit))) {
    return(points)
  }
  if (method == "youden" && !is.null(roc$proper) && roc$proper$da == 0 && roc$proper$c == 0) {
    # The chance line: the criterion is linear, no point between is better
    return(points)
  }
  n <- length(crit)
  for (i in which(crit >= c(-Inf, crit[-n]) & crit >= c(crit[-1], -Inf))) {
    range <- c(max(i - 1, 1), min(i + 1, n))
    # along the coordinate that changes most, where the curve is not steep
    along.se <- abs(diff(se[range])) > abs(diff(sp[range]))
    interval <- sort(if (along.se) se[range] else sp[range])
    if (interval[1] == interval[2]) {
      next
    }
    point <- function(at) {
      if (along.se) {
        list(se = at, sp = fitted_rates(roc, "sp", at / one) * one)
      } else {
        list(se = fitted_rates(roc, "se", at / one) * one, sp = at)
      }
    }
    criterion <- function(at) with(point(at), roc_utils_optim_crit(se, sp, one, weights, method))
    o <- optimize(criterion, interval, maximum = TRUE, tol = tolerance_best * one)
    # Rounding errors are not a gain: where the criterion is flat, the best
    # points are the tied ones
    if (o$objective - top > tolerance_best_gain * abs(top)) {
      points <- point(o$maximum)
      top <- o$objective
    }
  }
  points
}

# The criterion of roc_utils_optim_crit computed from the counts of an
# empirical curve, to select the "best" thresholds with an exact ==:
# youden is tp * n0 + tn * n1 and closest.topleft is
# -(fn^2 * n0^2 + fp^2 * n1^2), roc_utils_optim_crit scaled by n0 * n1 and
# n0^2 * n1^2, so they order the thresholds the same way. They are exact
# integers only with the default weights (r = 1) and while they stay below
# 2^53: NULL otherwise (and for smoothed curves), to select on
# roc_utils_optim_crit as before.
roc_utils_optim_crit_counts <- function(roc, weights, method) {
  r <- (1 - weights[2]) / (weights[1] * weights[2])
  if (!isTRUE(r == 1) || !inherits(roc, "roc") || !roc_utils_has_counts(roc)) {
    return(NULL)
  }
  n1 <- roc_utils_class_sizes(roc)[["cases"]]
  n0 <- roc_utils_class_sizes(roc)[["controls"]]
  scale <- ifelse(roc$percent, 100, 1)
  # round() inverts scale * k / n (see roc_utils_calc_coords)
  tp <- round(roc$sensitivities * n1 / scale)
  tn <- round(roc$specificities * n0 / scale)
  if (method == "youden") {
    if (2 * n0 * n1 > 2^53) {
      return(NULL)
    }
    tp * n0 + tn * n1
  } else {
    if (2 * n0^2 * n1^2 > 2^53) {
      return(NULL)
    }
    -((n1 - tp)^2 * n0^2 + (n0 - tn)^2 * n1^2)
  }
}

coord.is.monotone <- c(
  "threshold" = TRUE,
  "sensitivity" = TRUE,
  "specificity" = TRUE,
  "accuracy" = FALSE,
  "tn" = TRUE,
  "tp" = TRUE,
  "fn" = TRUE,
  "fp" = TRUE,
  "npv" = FALSE,
  "ppv" = FALSE,
  "tpr" = TRUE,
  "tnr" = TRUE,
  "fpr" = TRUE,
  "fnr" = TRUE,
  "fdr" = FALSE,
  "1-specificity" = TRUE,
  "1-sensitivity" = TRUE,
  "1-accuracy" = FALSE,
  "1-npv" = FALSE,
  "1-ppv" = FALSE,
  "precision" = FALSE,
  "recall" = TRUE,
  "lr_pos" = FALSE,
  "lr_neg" = FALSE,
  "youden" = FALSE,
  "closest.topleft" = FALSE,
  "precision.gain" = FALSE,
  "recall.gain" = TRUE,
  "rpp" = TRUE,
  "lift" = FALSE,
  "f1" = FALSE,
  "mcc" = FALSE,
  "dor" = FALSE
)

# What limits each coordinate from above (roc_utils_coords_range). They are
# all limited by 0 from below, except threshold and the gains (-Inf), and
# mcc (-1).
coord.upper.limit <- c(
  "threshold" = "unbounded",
  "sensitivity" = "rate",
  "specificity" = "rate",
  "accuracy" = "rate",
  "tn" = "controls",
  "tp" = "cases",
  "fn" = "cases",
  "fp" = "controls",
  "npv" = "rate",
  "ppv" = "rate",
  "tpr" = "rate",
  "tnr" = "rate",
  "fpr" = "rate",
  "fnr" = "rate",
  "fdr" = "rate",
  "1-specificity" = "rate",
  "1-sensitivity" = "rate",
  "1-accuracy" = "rate",
  "1-npv" = "rate",
  "1-ppv" = "rate",
  "precision" = "rate",
  "recall" = "rate",
  "lr_pos" = "unbounded",
  "lr_neg" = "unbounded",
  "youden" = "weighted",
  "closest.topleft" = "weighted",
  "precision.gain" = "gain",
  "recall.gain" = "gain",
  "rpp" = "rate",
  "lift" = "unbounded",
  "f1" = "rate",
  "mcc" = "correlation",
  "dor" = "unbounded"
)

coord.is.decreasing <- c(
  "threshold" = NA, # Depends on direction
  "sensitivity" = TRUE,
  "specificity" = FALSE,
  "accuracy" = NA,
  "tn" = FALSE,
  "tp" = TRUE,
  "fn" = FALSE,
  "fp" = TRUE,
  "npv" = NA,
  "ppv" = NA,
  "tpr" = TRUE,
  "tnr" = FALSE,
  "fpr" = TRUE,
  "fnr" = FALSE,
  "fdr" = NA,
  "1-specificity" = TRUE,
  "1-sensitivity" = FALSE,
  "1-accuracy" = NA,
  "1-npv" = NA,
  "1-ppv" = NA,
  "precision" = NA,
  "recall" = TRUE,
  "lr_pos" = NA,
  "lr_neg" = NA,
  "youden" = NA,
  "closest.topleft" = NA,
  "precision.gain" = NA,
  "recall.gain" = TRUE,
  "rpp" = TRUE,
  "lift" = NA,
  "f1" = NA,
  "mcc" = NA,
  "dor" = NA
)

# Which side of a monotone (input) coordinate is better: the side
# coords(interpolate = "conservative") meets
coord.higher.is.better <- c(
  "sensitivity" = TRUE,
  "specificity" = TRUE,
  "tn" = TRUE,
  "tp" = TRUE,
  "fn" = FALSE,
  "fp" = FALSE,
  "tpr" = TRUE,
  "tnr" = TRUE,
  "fpr" = FALSE,
  "fnr" = FALSE,
  "1-specificity" = FALSE,
  "1-sensitivity" = FALSE,
  "recall" = TRUE,
  "recall.gain" = TRUE,
  "rpp" = FALSE
)

# The class each monotone (input) coordinate counts: "all" for both
coord.class <- c(
  "sensitivity" = "cases",
  "specificity" = "controls",
  "tn" = "controls",
  "tp" = "cases",
  "fn" = "cases",
  "fp" = "controls",
  "tpr" = "cases",
  "tnr" = "controls",
  "fpr" = "controls",
  "fnr" = "cases",
  "1-specificity" = "controls",
  "1-sensitivity" = "cases",
  "recall" = "cases",
  "recall.gain" = "cases",
  "rpp" = "all"
)

# The midpoint of two neighbouring values of an input coordinate, where
# coords(interpolate = "nearest") breaks ties. The rates of an empirical
# curve with counts are scale * k / n (roc_utils_curve_points): build the
# midpoint the same way, with one rounding, so that a typed midpoint matches
# it exactly. Counts are exact already.
roc_utils_input_midpoint <- function(roc, input, below, above) {
  if (coord.upper.limit[[input]] == "rate" && inherits(roc, "roc") && roc_utils_has_counts(roc)) {
    sizes <- roc_utils_class_sizes(roc)
    n <- if (coord.class[[input]] == "all") sum(sizes) else sizes[[coord.class[[input]]]]
    scale <- if (roc$percent) 100 else 1
    return(scale * (round(below * n / scale) + round(above * n / scale)) / (2 * n))
  }
  (below + above) / 2
}

# The sensitivity at a recall gain v (see roc_utils_calc_coords), solved
# for se: n1 / (n1 + n0 * (1 - v)), on the scale of the curve
roc_utils_recall_gain_se <- function(roc, v) {
  sizes <- roc_utils_class_sizes(if (inherits(roc, "roc")) roc else attr(roc, "roc"))
  scale <- if (roc$percent) 100 else 1
  scale * sizes[["cases"]] / (sizes[["cases"]] + sizes[["controls"]] * (1 - v / scale))
}

# Get response and predictor(s) from a formula.
# This function takes care of all the logic to handle
# weights, subset, na.action etc. It handles formulas with
# and without data. It rejects certain na.actions, and weights unless the
# caller takes them (allow.weights = TRUE).
# @param call the call from the parent function
# @param ... the ... from the parent function
roc_utils_extract_formula <- function(formula, data, data.missing, call, ..., allow.weights = FALSE) {
  if (data.missing) {
    formula.terms <- terms(formula)
  } else {
    formula.terms <- terms(formula, data = data)
  }
  predictors <- attr(formula.terms, "term.labels")
  if (attr(formula.terms, "response") == 0) {
    stop("Error in the formula: a response is required in a formula of type response~predictor.")
  }

  indx <- match(c("formula", "data", "weights", "subset", "na.action"), names(call), nomatch = 0)
  if (indx[1] == 0) {
    stop("A formula argument is required")
  }
  # Keep the standard arguments and run them in model.frame
  temp <- call[c(1, indx)]
  temp[[1]] <- as.name("model.frame")
  if (indx[5] != 0) {
    na.action.value <- as.character(call[indx[5]])
    if (!na.action.value %in% c("na.pass", "na.fail", "stats::na.pass", "stats::na.fail")) {
      warning(paste0(
        sprintf("Value %s of na.action is not supported ", na.action.value),
        "and will break pairing in roc.test and are.paired. ",
        "Please use 'na.rm = TRUE' instead."
      ))
    }
  } else {
    temp$na.action <- "na.pass"
  }

  caller <- parent.frame(2)
  if (data.missing) {
    # The frames the user's call was made from, innermost first
    caller.frames <- rev(sys.frames()[seq_len(sys.parent(2))])
    m <- tryCatch(
      {
        # First try normally. This works if the formula refers to variables
        # on the caller's environment or an attached database.
        eval(temp, caller)
      },
      error = function(cond) {
        # A formula made outside with(data, roc(formula)), possibly with
        # roc() wrapped in other functions: the data is one of the frames the
        # call was made from. Only the data: the formula is the one given, not
        # a variable of its name in a frame
        temp$formula <- formula
        for (frame in caller.frames) {
          temp$data <- frame
          m <- try(eval(temp, caller), silent = TRUE)
          if (!inherits(m, "try-error")) {
            return(m)
          }
        }
        stop(cond)
      }
    )
  } else {
    m <- eval(temp, caller)
  }

  if (!is.null(model.weights(m))) {
    if (!allow.weights) {
      stop("weights are not supported in the formula of this function.")
    }
    m.weights <- as.vector(model.weights(m))
    m[["(weights)"]] <- NULL
  } else {
    m.weights <- NULL
  }

  if (length(predictors) != ncol(m) - 1) {
    stop("Invalid formula: only formulas of type response~predictor or response~predictor1+predictor2+... are supported.")
  }

  # The response as model.response() gives it, without the names: they are
  # the row names of the model frame
  frame <- unclass(m)
  attr(frame, "row.names") <- NULL

  return(list(
    response.name = names(m)[1],
    response = model.response(frame),
    predictor.names = names(m)[-1],
    predictors = m[-1],
    weights = m.weights
  ))
}

# Shared preconditions for the base-graphics add-on functions in
# R/plot.auc.R, R/plot.confint.R and R/plot.ci.R (polygon, max_polygon, arrows, text.auc and
# friends, plus the pre-existing plot.ci.se/plot.ci.sp/plot.ci.thresholds),
# so they fail with a clear message instead of a low-level graphics error.

roc_utils_stop_if_no_device <- function(fun.name) {
  if (dev.cur() == 1) {
    stop(sprintf("'%s' needs an open plot. Call plot() first, or pass it to plot(panel.first = ...).", fun.name))
  }
}

roc_utils_stop_if_no_auc <- function(x, arg = "x") {
  if (is.null(x$auc)) {
    stop(sprintf("'%s' has no 'auc': pass auc() of it instead.", arg))
  }
}

# Signals a deprecation warning with the class "deprecatedWarning" that
# .Deprecated() uses, so that it can be caught or muffled by class. 'call' is
# the pROC function that received the deprecated argument: by default the
# caller of this function; a helper passes on its own caller with sys.call(-1).
roc_utils_deprecated <- function(msg, call = sys.call(-1)) {
  warning(warningCondition(msg, class = "deprecatedWarning", call = call))
}

# 'parallel' was deprecated in 1.19 when the bootstrap became sequential. The
# argument is still accepted so that old scripts keep running, but it has no
# effect: warn rather than silently ignoring a request to go parallel.
roc_utils_warn_deprecated_parallel <- function(parallel) {
  if (!identical(parallel, FALSE)) {
    roc_utils_deprecated("'parallel' is deprecated and ignored; use 'cl' instead.", call = sys.call(-1))
  }
}

# The arguments of coords deprecated in 1.19. The caller passes whether each
# one was explicitly set to TRUE.
roc_utils_warn_deprecated_coords <- function(drop, as.matrix, transpose, as.list) {
  call <- sys.call(-1)
  if (drop) {
    roc_utils_deprecated("'drop' is deprecated.", call = call)
  }
  if (as.matrix) {
    roc_utils_deprecated("'as.matrix' is deprecated.", call = call)
  }
  if (transpose) {
    roc_utils_deprecated("'transpose = TRUE' is deprecated.", call = call)
  }
  if (as.list) {
    roc_utils_deprecated("'as.list' is deprecated.", call = call)
  }
}

# The curve to store in attr(, "roc") of an object built from it: without its
# AUC and CI, which would hold further copies of the curve (all written out by
# serialize()).
roc_utils_bare_curve <- function(roc) {
  roc$auc <- NULL
  roc$ci <- NULL
  roc
}

# The AUC of a curve with the curve in attr(, "roc"), as stored in a curve or
# a CI: roc.test, cov and var strip it from the AUCs they are given, and the
# AUC computed by roc_cc_nochecks() holds the curve as it was then.
roc_utils_auc_with_curve <- function(roc) {
  auc <- roc$auc
  attr(auc, "roc") <- roc_utils_bare_curve(roc)
  auc
}

# The curve of 'x' with the AUC that var, cov, roc.test and power.roc.test
# compute on in $auc:
# - an area (auc or basic.auc object): its curve, with the area without its
#   curve unless 'keep.curve' (the AUC of the curves returned by roc.test has
#   none, and that returned by power.roc.test has it, as for a curve);
# - with reuse.auc = TRUE, the AUC already in $auc (stored in the curve, or
#   from the area), otherwise auc() with the partial AUC arguments in '...'.
#   Both are superseded (see ?all_in_one_calls).
# Named smooth.roc: smooth = TRUE in '...' (default methods) would match it.
roc_utils_with_auc <- function(x, reuse.auc = TRUE, ..., keep.curve = FALSE) {
  if (inherits(x, "basic.auc")) {
    roc <- roc_utils_curve_of_area(x)
    if (!keep.curve) {
      attr(x, "roc") <- NULL
    }
    roc$auc <- x
    x <- roc
  }
  if (is.null(x$auc) || !reuse.auc) {
    x$auc <- if (inherits(x, "smooth.roc")) auc(smooth.roc = x, ...) else auc(x, ...)
  }
  x
}

# The curve of an area (auc, aupr or auprg). The AUC of the curves returned
# by roc.test has none, as in pROC 1.19.1.
roc_utils_curve_of_area <- function(area) {
  roc <- attr(area, "roc")
  if (is.null(roc)) {
    stop("This area has no ROC curve: pass the curve instead.")
  }
  roc
}

# Returns the empirical ROC curve a smooth.roc was built from, with the AUC
# specification of the smoothed curve (partial.auc etc.) rather than the one
# of the empirical curve, so that the smoothed curve can be rebuilt as it was.
roc_utils_unsmooth <- function(smooth.roc) {
  roc <- attr(smooth.roc, "roc")
  if (!is.null(smooth.roc$auc)) {
    # Only the specification matters: the (corrected) partial AUC of the
    # empirical curve may not be defined, and is never reported
    roc$auc <- auc(roc,
      partial.auc = attr(smooth.roc$auc, "partial.auc"),
      partial.auc.focus = attr(smooth.roc$auc, "partial.auc.focus"),
      partial.auc.correct = attr(smooth.roc$auc, "partial.auc.correct"),
      allow.invalid.partial.auc.correct = TRUE
    )
  }
  return(roc)
}

# Smooths 'roc' again as a curve smoothed with 'smoothing.args' (the
# smoothing.args of a smooth.roc). Every replay of a smoothing goes through
# here: roc.test, cov, are.paired and the bootstrap of smoothed curves.
# - The stored arguments are passed as values (quote = TRUE): a language
#   object such as roc(..., plot = TRUE, main = quote(italic(x))) stored is
#   not evaluated again.
# - The AUC specification is not a smoothing argument (smooth(r, partial.auc =
#   ...) stores it): it is kept in the auc of the curve.
# - The CI of 'roc' is dropped: smooth.roc(reuse.ci = TRUE) would bootstrap it
#   again. So is its AUC, unless reuse.auc is TRUE: the callers that only need
#   the curve (bootstrap replicates) should not compute it.
roc_utils_resmooth <- function(roc, smoothing.args, reuse.auc = FALSE) {
  roc$ci <- NULL
  if (!reuse.auc) {
    roc$auc <- NULL
  }
  smoothing.args[roc_utils_auc_arg_names] <- NULL
  do.call(smooth.roc, c(list(roc = roc), smoothing.args), quote = TRUE)
}

# Smooths 'roc' again as 'smooth.roc', for the curves returned to the user.
# The replay passes the stored values: it cannot recover the call of
# 'smooth.roc' nor the names of its density functions (fitdistr), which are
# taken with substitute(). Take them from 'smooth.roc', also on the copy of
# the curve that the AUC computed in the replay keeps.
roc_utils_resmooth_as <- function(roc, smooth.roc, reuse.auc = FALSE) {
  as.source <- function(curve) {
    curve$call <- smooth.roc$call
    if (identical(curve$smoothing.args$method, "fitdistr")) {
      curve$fit.controls$densfun <- smooth.roc$fit.controls$densfun
      curve$fit.cases$densfun <- smooth.roc$fit.cases$densfun
    }
    curve
  }
  curve <- as.source(roc_utils_resmooth(roc, smooth.roc$smoothing.args, reuse.auc))
  if (!is.null(curve$auc)) {
    attr(curve$auc, "roc") <- as.source(attr(curve$auc, "roc"))
  }
  curve
}

# Was the calling function reached as a method, by the S3 dispatch of
# 'generic'? UseMethod() then defines .Generic in its frame.
roc_utils_dispatched_from <- function(generic) {
  identical(get0(".Generic", envir = parent.frame(), inherits = FALSE), generic)
}

# The plot of roc(..., plot = TRUE). The dots may carry ci.coords()' 'x'
# (roc(..., ci = TRUE, of = "coords", x = ...)), which would bind to the 'x'
# of the plot method and replace the curve: capture it here so it is not forwarded.
roc_utils_plot_roc <- function(curve, ..., x) {
  plot.basic.roc(curve, ...)
}

# axis() for plot.roc() without explicit labels. The 'lab' graphical parameter
# (number of ticks, used by plot()) would partially match the 'labels' argument
# of axis(): capture it here so it is not forwarded.
roc_utils_axis <- function(..., lab) {
  axis(...)
}

# smooth.roc() for roc(..., smooth = TRUE). roc() forwards the same ... to
# smooth.roc, auc, ci and plot.roc. Capture here the few names of the other
# functions that the smoothers would take (as plot.default does for Axis):
# - x (ci.coords) would become the data of density() (BUG-076, BUG-133);
# - panel.first and panel.last (plot.roc) would be forced before the plot
#   exists when smooth.roc stores the dots (BUG-161);
# - partial.auc, partial.auc.focus, partial.auc.correct and
#   allow.invalid.partial.auc.correct (auc) would be passed to fitdistr and
#   the density function (BUG-042);
# - adj (graphical parameter) would partially match the adjust of density
#   smoothing (BUG-169).
# Everything else is forwarded as is.
roc_utils_smooth_roc <- function(roc, smooth.method, smooth.n, ...,
                                 x, panel.first, panel.last,
                                 partial.auc, partial.auc.focus, partial.auc.correct,
                                 allow.invalid.partial.auc.correct, adj) {
  smooth.roc(roc, method = smooth.method, n = smooth.n, ...)
}

# roc() for the default and formula methods of ci, ci.auc, ci.se and ci.sp. Their
# ... also holds the method of the CI ("delong", "bootstrap" or "ml"), which roc(smooth = TRUE)
# would pass to smooth.roc as a second 'method' (BUG-166): capture it here.
roc_utils_roc_ci <- function(response, predictor, ..., method) {
  roc.default(response, predictor, ...)
}

# The AUC specification, which smooth.roc stores in smoothing.args when it is
# passed to it (see roc_utils_resmooth)
roc_utils_auc_arg_names <- c("partial.auc", "partial.auc.focus", "partial.auc.correct", "allow.invalid.partial.auc.correct")

# Curves smoothed from numeric densities cannot be resampled
roc_utils_stop_if_numeric_density <- function(smooth.roc, what) {
  args <- smooth.roc$smoothing.args
  if (is.null(args) || is.numeric(args$density.cases) || is.numeric(args$density.controls)) {
    stop(sprintf("Cannot compute %s ROC curves smoothed with numeric density.controls and density.cases.", what))
  }
}

# Set the call of a curve built by a wrapper (and the variable names, for the
# formula methods), also on the copies the curve keeps: the curve a smoothed
# curve was built from (attr(x, "roc"), from which print() takes the data
# names), and the curves stored in its AUC and CI.
roc_utils_set_call_names <- function(roc, call, predictor.name = NULL, response.name = NULL) {
  roc$call <- call
  if (!is.null(predictor.name)) {
    roc$predictor.name <- predictor.name
    roc$response.name <- response.name
  }
  set <- function(x) if (is.null(x)) x else roc_utils_set_call_names(x, call, predictor.name, response.name)
  attr(roc, "roc") <- set(attr(roc, "roc"))
  if (!is.null(roc$auc)) attr(roc$auc, "roc") <- set(attr(roc$auc, "roc"))
  if (!is.null(roc$ci)) {
    attr(roc$ci, "roc") <- set(attr(roc$ci, "roc"))
    if (!is.null(attr(roc$ci, "auc"))) attr(attr(roc$ci, "auc"), "roc") <- set(attr(attr(roc$ci, "auc"), "roc"))
  }
  roc
}


# The coordinates of the thresholds marked by points() and
# geom_roc_threshold(), with a 'threshold' column (NA on smoothed curves).
# Only real thresholds are marked: with a partial AUC, coords(curve, "all")
# also returns the interpolated limits of the window, with an NA threshold.
roc_utils_marked_thresholds <- function(curve, thresholds, best.method, best.weights) {
  smoothed <- !inherits(curve, "roc")
  # Only an empirical curve has thresholds: only "best" can be marked on the others
  if (smoothed && !identical(coords_special_x(thresholds, roc = curve), "best")) {
    stop("Only 'best' 'thresholds' can be marked on a smoothed, average or density ROC curve.", call. = FALSE)
  }
  co <- coords(curve, thresholds, best.method = best.method, best.weights = best.weights)
  if (!smoothed && !is.null(co) && is.null(co$threshold)) {
    # Only "precision-recall" has no threshold by default
    stop("The points of the precision-recall curve ('thresholds = \"precision-recall\"') cannot be marked.", call. = FALSE)
  }
  if (is.null(co)) { # no coordinates (e.g. no point in the partial AUC window)
    co <- data.frame(threshold = numeric(0), specificity = numeric(0), sensitivity = numeric(0))
  } else if (smoothed) {
    co$threshold <- rep(NA_real_, nrow(co))
  } else {
    co <- co[!is.na(co$threshold), , drop = FALSE]
  }
  co
}

# Labels of the thresholds marked by points() (and plot.roc(print.thres)) and
# geom_roc_threshold: threshold (the level for ordered predictors),
# specificity, sensitivity. With the default pattern (NULL), the threshold is
# shown as R prints a number, each one on its own (format() of the vector
# would pad them to common decimals); a custom pattern gets the number.
# NULL for no labels (pattern = NA).
roc_utils_threshold_labels <- function(pattern, threshold, specificity, sensitivity, percent) {
  if (length(pattern) == 1 && is.na(pattern)) {
    return(NULL)
  }
  if (is.ordered(threshold) || is.character(threshold)) {
    threshold <- as.character(threshold)
  }
  if (is.null(pattern)) {
    pattern <- if (percent) "%s (%.1f%%, %.1f%%)" else "%s (%.3f, %.3f)"
    if (is.numeric(threshold)) {
      threshold <- vapply(threshold, format, "")
    }
  }
  sprintf(pattern, threshold, specificity, sensitivity)
}

# The ML method (var_roc_ml) applies to the full AUC ('auc', that of the
# curve by default) of curves smoothed with method = "binormal" or "proper"
roc_utils_has_ml <- function(roc, auc = roc$auc) {
  inherits(roc, "smooth.roc") && !isTRUE(has.partial.auc.basic.auc(auc)) && has_fitted_parameters(roc)
}

# The error of DeLong's method for 'what' it does not support
roc_utils_no_delong <- function(what, method = "delong") {
  sprintf("%s is not supported for %s. Use method=\"bootstrap\" instead.", roc_utils_delong_name(method), what)
}

# The name of DeLong's method or its unbiased variant in messages
roc_utils_delong_name <- function(method) {
  if (method == "unbiased") "The unbiased method" else "DeLong's method"
}

# The error of Hanley and McNeil's method for 'what' it does not support
roc_utils_no_hanley_mcneil <- function(what) {
  sprintf("Hanley and McNeil's method is not supported for %s. Use method=\"bootstrap\" instead.", what)
}

# The error of Obuchowski's method for smoothed curves
roc_utils_no_obuchowski_smooth <- "Obuchowski method is not supported for smoothed ROCs. Use method=\"bootstrap\" instead."

roc_utils_stop_if_no_ml <- function(roc, auc = roc$auc, call = sys.call()) {
  if (!roc_utils_has_ml(roc, auc)) {
    stop(simpleError("The ML method is only supported for the full AUC of curves smoothed with method=\"binormal\" or \"proper\". Use method=\"bootstrap\" instead.", call))
  }
}

# The bootstrap fits smoothed curves again at each replicate, which takes
# hours for paired curves smoothed with method = "proper", and they have no
# ML method: no method is chosen for them
roc_utils_stop_if_paired_proper <- function(curves) {
  if (!all(vapply(lapply(curves, `[[`, "proper"), is.null, logical(1)))) {
    stop("No method is selected automatically for paired ROC curves smoothed with method=\"proper\": the bootstrap would take very long. Test the curves as unpaired with paired=FALSE, or smooth them with method=\"binormal\".", call. = FALSE)
  }
}

# Whether both curves were smoothed with method = "binormal": the ML method
# of paired curves (binormal_paired_fit) applies to them
roc_utils_has_binormal_fits <- function(roc1, roc2) {
  !is.null(roc1$binormal) && !is.null(roc2$binormal)
}

# The other curve with an ML method is a proper one, whose bootstrap takes
# hours (roc_utils_stop_if_paired_proper)
roc_utils_stop_if_no_paired_ml <- function(roc1, roc2) {
  if (!roc_utils_has_binormal_fits(roc1, roc2)) {
    stop("The ML method is only supported for paired ROC curves smoothed with method=\"binormal\".", call. = FALSE)
  }
}

# The bootstrap percentiles of the AUC have no scale
roc_utils_warn_scale_bootstrap <- function(method, scale.given, call) {
  if (method == "bootstrap" && scale.given) {
    warning(simpleWarning("'scale' is ignored with the bootstrap method.", call))
  }
}

# CI of an AUC with standard error sd, as (lower, AUC, upper), on the
# given scale ("auc" or "logit")
roc_utils_auc_ci <- function(auc, sd, conf.level, scale, sides) {
  if (scale == "logit") {
    roc_utils_logit_ci(auc, sd, conf.level, sides)
  } else {
    roc_utils_normal_ci(auc, sd, conf.level, sides)
  }
}

# The standard confidence interval of an AUC, AUC +- z SE (Efron &
# Tibshirani 1993, p. 154, Eq. 12.5), as (lower, AUC, upper), bounded to
# [0, 1]: the bounds can go beyond in rare cases. Exactly the DeLong CI of
# pROC 1.19 and before. A one-sided interval extends to 0 or 1.
roc_utils_normal_ci <- function(auc, sd, conf.level, sides) {
  tail <- roc_utils_ci_tail(conf.level, sides)
  ci <- qnorm(c(tail, .5, 1 - tail), mean = auc, sd = sd)
  if (sides == "upper") {
    ci[1] <- 0
  } else if (sides == "lower") {
    ci[3] <- 1
  }
  ci[ci > 1] <- 1
  ci[ci < 0] <- 0
  ci
}

# CI of an AUC with standard error sd, as (lower, AUC, upper): a normal
# interval on the logit scale, which stays within (0, 1) (Pepe 2003, p. 107).
# A one-sided interval extends to 0 or 1.
roc_utils_logit_ci <- function(auc, sd, conf.level, sides) {
  if (is.na(sd)) {
    # undefined variance (binormal_vcov): no bound, as roc_utils_normal_ci
    return(c(if (sides == "upper") 0 else NA_real_, auc, if (sides == "lower") 1 else NA_real_))
  }
  # sd == 0 (AUC of 0 or 1, or all values tied): no interval; the logit interval would be NaN.
  # conf.level == 0: no two-sided interval either, and plogis(qlogis(auc)) can be 1 ulp off auc
  if (sd == 0 || (conf.level == 0 && sides == "two.sided")) {
    half <- 0
  } else {
    half <- qnorm(1 - roc_utils_ci_tail(conf.level, sides)) * sd / (auc * (1 - auc))
  }
  c(
    if (sides == "upper") 0 else if (half == 0) auc else plogis(qlogis(auc) - half),
    auc,
    if (sides == "lower") 1 else if (half == 0) auc else plogis(qlogis(auc) + half)
  )
}

# Probability left out on each bounded side of a CI
roc_utils_ci_tail <- function(conf.level, sides) {
  if (sides == "two.sided") (1 - conf.level) / 2 else 1 - conf.level
}

# Percentile CI of the bootstrap replicates x, with their median. A one-sided
# interval extends to the limit of the range of the values x can take.
# Without any replicate there is no interval: all NA.
roc_utils_ci_quantile <- function(x, conf.level, sides, range) {
  tail <- roc_utils_ci_tail(conf.level, sides)
  ci <- quantile(x, c(if (sides == "upper") 0 else tail, .5, if (sides == "lower") 1 else 1 - tail), na.rm = TRUE)
  if (sides == "upper" && !anyNA(ci)) {
    ci[1] <- range[1]
  } else if (sides == "lower" && !anyNA(ci)) {
    ci[3] <- range[2]
  }
  ci
}

# Range of the values the coordinates 'ret' of a curve can take, with ret in
# columns: the limits of a one-sided CI. Counts are limited by the size of
# their class, which is the whole sample in a non-stratified bootstrap. With
# observation weights a resample can draw the largest weight every time: the
# size times the largest weight.
roc_utils_coords_range <- function(ret, roc, best.weights, stratified) {
  max <- ifelse(roc$percent, 100, 1)
  r <- (1 - best.weights[2]) / (best.weights[1] * best.weights[2])
  weights <- roc_utils_class_weights(roc)
  n <- c(cases = length(roc$cases), controls = length(roc$controls))
  if (!stratified) {
    n[] <- sum(n)
    weights$cases <- weights$controls <- unlist(weights)
  }
  if (!is.null(weights)) {
    n <- n * vapply(weights[names(n)], max, numeric(1))
  }
  upper <- c(n, rate = max, gain = max, weighted = max * (1 + r), correlation = 1, unbounded = Inf)[coord.upper.limit[ret]]
  lower <- ifelse(ret == "threshold" | coord.upper.limit[ret] == "gain", -Inf, ifelse(coord.upper.limit[ret] == "correlation", -1, 0))
  range <- rbind(lower, upper)
  colnames(range) <- ret
  range
}

# Range of the values an AUC can take, in fraction: the limits of a one-sided CI
roc_utils_auc_range <- function(auc) {
  partial.auc <- attr(auc, "partial.auc")
  range <- c(0, roc_utils_max_partial_auc(partial.auc, FALSE))
  if (isTRUE(attr(auc, "partial.auc.correct"))) {
    min <- roc_utils_min_partial_auc(partial.auc, FALSE)
    range <- (1 + (range - min) / (range[2] - min)) / 2 # McClish, as in auc()
  }
  range
}

# Validates a list of curves for roc.test.list and cov.list. Returns:
# - rocs: the empirical curves, carrying the AUC specifications;
# - has.ml: whether the curves as given have an ML variance (roc_utils_has_ml);
# - smoothing.args: the smoothing.args of the smoothed curves, NULL for the others;
# - curves: the curves as they are tested and returned, the smoothed ones
#   without their CI;
# - paired: whether the curves are tested as paired (roc_utils_paired_list);
# - paired.ml: whether they are two paired curves smoothed with
#   method = "binormal", which have a paired fit (binormal_paired_fit);
# - type: for a list of aupr or auprg objects, their class: the areas under
#   the PR or PRG curve of their curves are compared, not their AUCs.
# 'what' completes the error for a smoothing that cannot be replayed.
roc_utils_list_rocs <- function(rocs, paired, what, na.action = stats::na.pass) {
  if (length(rocs) < 2) {
    stop("At least 2 ROC curves are required.")
  }
  type <- NULL
  if (any(vapply(rocs, inherits, logical(1), c("aupr", "auprg")))) {
    type <- class(rocs[[1]])
    if (!all(vapply(rocs, inherits, logical(1), type))) {
      stop("'aupr' or 'auprg' objects can only be compared with objects of the same class.")
    }
    rocs <- lapply(rocs, attr, "roc")
  }
  smoothing.args <- vector("list", length(rocs))
  has.ml <- logical(length(rocs))
  for (i in seq_along(rocs)) {
    roc <- rocs[[i]]
    if (inherits(roc, "auc") || (inherits(roc, c("roc", "smooth.roc")) && is.null(type))) {
      # (the curves of PR areas need no AUC)
      roc <- roc_utils_with_auc(roc)
    }
    has.ml[i] <- roc_utils_has_ml(roc)
    if (inherits(roc, "smooth.roc")) {
      roc_utils_stop_if_numeric_density(roc, what)
      smoothing.args[[i]] <- roc$smoothing.args
    }
    if (!inherits(roc_utils_empirical_curve(roc), "roc")) {
      stop("All the elements of the list must be 'roc', 'smooth.roc' or 'auc' objects.")
    }
    rocs[i] <- list(roc)
  }
  paired <- roc_utils_paired_list(rocs, paired)
  # Paired curves with 'na.action' (built again if it removes patients), and
  # the positions of the observations of each patient in them
  pairing <- NULL
  if (paired) {
    pair <- roc_utils_pair_inputs(rocs, na.action)
    rocs[] <- pair$rocs
    pairing <- pair[c("cases", "controls")]
  }
  # The empirical curves (rocs) and the curves as tested (curves): the
  # smoothed ones as paired, without their CI
  curves <- rocs
  for (i in seq_along(rocs)) {
    if (inherits(rocs[[i]], "smooth.roc")) {
      curves[[i]]$ci <- NULL
      rocs[[i]] <- roc_utils_unsmooth(rocs[[i]])
    }
  }
  list(
    rocs = rocs, has.ml = has.ml, smoothing.args = smoothing.args, curves = curves, paired = paired, pairing = pairing,
    paired.ml = paired && length(rocs) == 2 && roc_utils_has_binormal_fits(curves[[1]], curves[[2]]),
    type = type
  )
}

# The (partial) AUCs of the curves of the value 'x' of roc_utils_list_rocs,
# or their areas under the PR or PRG curve
roc_utils_list_theta <- function(x) {
  vapply(x$curves, function(curve) {
    if (is.null(x$type)) as.numeric(curve$auc) else bootstrap.pr.statistic(curve, x$type)
  }, numeric(1))
}

# The method of roc.test.list and cov.list ('method' is NULL if missing) among
# 'methods', as roc.test.roc and cov.roc choose it. 'x' is the value of
# roc_utils_list_rocs. Also checks the AUC specifications.
roc_utils_list_method <- function(x, method, methods) {
  if (!is.null(x$type)) {
    return(roc_utils_pr_method(if (is.null(method)) "bootstrap" else method))
  }
  rocs <- x$rocs
  smoothing.args <- x$smoothing.args
  partial <- any(vapply(rocs, function(roc) has.partial.auc(roc$auc), logical(1)))
  smoothed <- !all(vapply(smoothing.args, is.null, logical(1)))
  same.direction <- length(unique(vapply(rocs, `[[`, character(1), "direction"))) == 1
  weighted <- !all(vapply(lapply(rocs, `[[`, "weights"), is.null, logical(1)))
  if (is.null(method)) {
    if (x$paired) {
      roc_utils_stop_if_paired_proper(x$curves)
    }
    if (partial) {
      method <- "bootstrap"
    } else if ("ml" %in% methods && all(x$has.ml) && (!x$paired || x$paired.ml)) {
      method <- "ml"
    } else if (smoothed || !same.direction || weighted) {
      # other smoothings, or other paired curves, different directions and observation weights: bootstrap
      method <- "bootstrap"
    } else {
      method <- "delong"
    }
  } else {
    method <- tryCatch(match.arg(method, methods), error = function(e) {
      available <- paste0("\"", methods, "\"")
      stop(sprintf(
        "Only method = %s and %s are available for a list of ROC curves.",
        paste(available[-length(available)], collapse = ", "), available[length(available)]
      ), call. = FALSE)
    })
    if (method == "ml") {
      if (!all(x$has.ml)) {
        roc_utils_stop_if_no_ml(NULL) # the error of the two-curve test
      }
      if (x$paired) {
        if (length(rocs) > 2) {
          stop("The ML method is not supported for more than two paired ROC curves. Use method=\"bootstrap\" instead.")
        }
        roc_utils_stop_if_no_paired_ml(x$curves[[1]], x$curves[[2]])
      }
    }
    if (method %in% c("delong", "unbiased")) {
      if (partial) {
        stop(roc_utils_no_delong("partial AUC", method))
      }
      if (smoothed) {
        stop(roc_utils_no_delong("smoothed ROCs", method))
      }
      if (method == "unbiased" && x$paired) {
        delong_stop_if_partially_paired(x$pairing)
      }
      if (!same.direction) {
        warning(sprintf("%s should not be applied to ROC curves with a different direction.", roc_utils_delong_name(method)))
      }
    }
  }
  roc_utils_warn_different_specifications(lapply(rocs, `[[`, "auc"), smoothing.args)
  method
}

# Warns if the AUCs of the curves compared by roc.test, cov and
# power.roc.test are not the same measure, or if their smoothings differ.
# The curves can have different scales: the partial AUC bounds are compared
# on fractions.
roc_utils_warn_different_specifications <- function(aucs, smoothing.args = list()) {
  specs <- lapply(aucs, function(auc) {
    spec <- attributes(auc)
    if (isTRUE(spec$percent) && is.numeric(spec$partial.auc)) {
      spec$partial.auc <- spec$partial.auc / 100
    }
    spec[setdiff(names(spec), c("percent", "roc", "aucs", "class"))]
  })
  if (!all(vapply(specs[-1], identical, logical(1), specs[[1]]))) {
    warning(warningCondition("Different AUC specifications in the ROC curves. Enforcing the inconsistency, but unexpected results may be produced.", call = sys.call(-1)))
  }
  if (!all(vapply(smoothing.args[-1], identical, logical(1), smoothing.args[[1]]))) {
    warning(warningCondition("Different smoothing parameters in the ROC curves. Enforcing the inconsistency, but unexpected results may be produced.", call = sys.call(-1)))
  }
}

# A factor W of the covariance matrix of the columns of x: cov(x) = W'W.
# Fewer than two rows give NA, as cov().
# Without centring, the size of the values that W is the difference of: the
# rounding error of W is relative to it (roc_test_contrasts).
roc_utils_cov_factor <- function(x, centre = TRUE) {
  if (nrow(x) < 2) {
    return(matrix(NA_real_, 1, ncol(x)))
  }
  (if (centre) sweep(x, 2, colMeans(x)) else abs(x)) / sqrt(nrow(x) - 1)
}

# (Partial) AUCs (theta) of a list of curves ('x' is the value of
# roc_utils_list_rocs), their covariance matrix S and a factor W of it
# (S = W'W, and absW: roc_test_contrasts), on the scale of the curves.
# DeLong with partially paired curves: no W, but absS (delong.cov). With the bootstrap, S is the
# covariance matrix of the resampled AUCs, returned as resampled.values.
roc_utils_list_calcs <- function(x, method, boot.n, boot.stratified, progress, cl) {
  # ML and DeLong compute in fractions: the scale of each curve
  scale <- vapply(x$curves, function(curve) ifelse(curve$percent, 100, 1), numeric(1))
  if (method == "ml") {
    if (x$paired) {
      # Two paired curves: the AUCs and the covariance matrix of their paired fit
      fit <- binormal_paired_fit(x$rocs[[1]], x$rocs[[2]], x$curves[[1]]$binormal, x$curves[[2]]$binormal, x$pairing)
      theta <- fit$auc * scale
      S <- fit$vcov * tcrossprod(scale)
      W <- if (anyNA(S)) S else chol(S) # NA: an undefined variance (binormal_vcov)
    } else {
      # Unpaired curves are independent: only their variances
      theta <- vapply(x$curves, function(curve) as.numeric(curve$auc), numeric(1))
      S <- diag(vapply(x$curves, var_roc_ml, numeric(1)) * scale^2)
      W <- sqrt(S)
    }
    rownames(S) <- colnames(S) <- names(x$rocs)
    return(list(theta = theta, S = S, W = W, absW = abs(W)))
  }
  if (method == "unbiased") {
    # No factor W: S and absS (roc_test_contrasts). Unpaired curves are
    # independent: only their variances.
    if (x$paired) {
      calcs <- delong_unbiased_cov(x$rocs)
    } else {
      each <- lapply(x$rocs, function(roc) delong_unbiased_cov(list(roc)))
      diagonal <- function(term) diag(vapply(each, function(calcs) calcs[[term]][[1, 1]], numeric(1)), nrow = length(each))
      calcs <- list(theta = vapply(each, `[[`, numeric(1), "theta"), S = diagonal("S"), absS = diagonal("absS"))
    }
    rownames(calcs$S) <- colnames(calcs$S) <- names(x$rocs)
    return(list(theta = calcs$theta * scale, S = calcs$S * tcrossprod(scale), absS = calcs$absS * tcrossprod(scale)))
  }
  if (method == "delong") {
    if (x$paired && anyNA(unlist(x$pairing))) {
      # Partially paired: S has no factor W (delong.cov), only a bound absS
      # of the size of its terms (roc_test_contrasts)
      calcs <- delong.cov(x$rocs, pairing = x$pairing)
      rownames(calcs$S) <- colnames(calcs$S) <- names(x$rocs)
      return(list(theta = calcs$theta * scale, S = calcs$S * tcrossprod(scale), absS = calcs$absS * tcrossprod(scale)))
    }
    if (x$paired) {
      calcs <- delong.cov(x$rocs)
    } else {
      # Unpaired curves are independent: only their variances
      each <- lapply(x$rocs, function(roc) delong.cov(list(roc)))
      S <- diag(vapply(each, function(calcs) calcs$S[[1, 1]], numeric(1)))
      rownames(S) <- colnames(S) <- names(x$rocs)
      rows <- vapply(each, function(calcs) nrow(calcs$W), integer(1))
      W <- absW <- matrix(0, sum(rows), length(each))
      cells <- cbind(seq_len(sum(rows)), rep(seq_along(each), rows))
      W[cells] <- unlist(lapply(each, `[[`, "W"))
      absW[cells] <- unlist(lapply(each, `[[`, "absW"))
      calcs <- list(theta = vapply(each, `[[`, numeric(1), "theta"), S = S, W = W, absW = absW)
    }
    # the placements are on the 0-1 scale
    return(list(theta = calcs$theta * scale, S = calcs$S * tcrossprod(scale), W = t(t(calcs$W) * scale), absW = t(t(calcs$absW) * scale)))
  }
  resampled.values <- bootstrap.list(x$rocs, x$smoothing.args, x$pairing, boot.n, boot.stratified,
    progress = roc_utils_normalise_progress(progress), cl = cl, type = x$type
  )
  S <- stats::cov(t(resampled.values))
  rownames(S) <- colnames(S) <- names(x$rocs)
  list(
    theta = roc_utils_list_theta(x),
    S = S, W = roc_utils_cov_factor(t(resampled.values)),
    absW = roc_utils_cov_factor(t(resampled.values), centre = FALSE), resampled.values = resampled.values
  )
}
