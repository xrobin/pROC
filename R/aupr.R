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

# Areas under the precision-recall (aupr) and precision-recall-gain (auprg)
# curves. The objects mirror 'auc': a number with the curve in attr(, "roc")
# and its scale in attr(, "percent"). They are not 'auc' objects: the
# functions taking an 'auc' would treat them as ROC AUCs.

aupr <- function(roc) {
  UseMethod("aupr")
}

auprg <- function(roc) {
  UseMethod("auprg")
}

aupr.roc <- function(roc) {
  roc_utils_pr_area(roc, "aupr")
}

auprg.roc <- function(roc) {
  roc_utils_pr_area(roc, "auprg")
}

aupr.clustered.roc <- aupr.roc
auprg.clustered.roc <- auprg.roc

# The area object of class 'type' ("aupr" or "auprg"), on the scale of the
# curve. Without cases or controls there is no area.
# The class has no "numeric": power.roc.test() would take the area as an
# expected AUC.
roc_utils_pr_area <- function(roc, type) {
  area <- if (any(roc_utils_class_sizes(roc) == 0)) NA_real_ else bootstrap.pr.statistic(roc, type)
  attr(area, "percent") <- roc$percent
  attr(area, "roc") <- roc_utils_bare_curve(roc)
  class(area) <- type
  area
}

# The area under the PR or PRG curve as a function of the curve, for the
# class 'type' of the area ("aupr" or "auprg")
roc_utils_pr_statistic <- function(type) {
  switch(type,
    aupr = roc_utils_aupr,
    auprg = roc_utils_auprg
  )
}

roc_utils_pr_method <- function(method) {
  tryCatch(match.arg(method, "bootstrap"), error = function(e) {
    stop("Only method = \"bootstrap\" is available for the areas under the precision-recall and precision-recall-gain curves.", call. = FALSE)
  })
}

# The prevalence: the (weighted) share of the cases, on the scale of the
# curve. It is the precision without discrimination.
roc_utils_prevalence <- function(roc) {
  sizes <- roc_utils_class_sizes(roc)
  sizes[["cases"]] / sum(sizes) * ifelse(roc$percent, 100, 1)
}

# The area without discrimination under the PR or PRG curve ('type') of a curve
roc_utils_pr_null <- function(roc, type) {
  if (type == "aupr") roc_utils_prevalence(roc) else 0
}

# Area under the precision-recall curve as a fraction, with the continuous
# interpolation of Keilwagen et al. (2014). Between two adjacent points A and
# B of the curve, FP is linear in TP with slope h = dFP / dTP (eq. 1), and
# the area is (eq. 6, with r = TP / R, R the number of cases, a = 1 + h and
# b = (FP_A - h TP_A) / R):
#   (1 / a) * (dr - (b / a) * log((a r_B + b) / (a r_A + b)))
# Computed on the counts, where a = d / dTP with d = dTP + dFP,
# b = nb / dTP with nb = FP_A dTP - dFP TP_A, and a r + b is TP + FP. On a
# segment from the origin nb is exactly 0, as b: the area is then dr / a
# (Table 3), and that of a curve without discrimination is
# exactly the prevalence (roc_utils_prevalence).
# The whole curve, whatever the partial AUC of the curve.
roc_utils_aupr <- function(roc) {
  points <- coords(roc_utils_bare_curve(roc), "all", ret = c("tp", "fp"))
  # divided by a power of 2, which is exact: products of very large or small
  # weights would overflow
  cases <- roc_utils_class_sizes(roc)[["cases"]]
  unit <- 2^floor(log2(cases))
  points <- points[order(points$tp, points$fp), ] / unit
  a <- points[-nrow(points), ]
  dtp <- diff(points$tp)
  dfp <- diff(points$fp)
  d <- dtp + dfp
  nb <- a$fp * dtp - dfp * a$tp
  log.term <- ifelse(nb == 0, 0, nb / d * log1p(d / (a$tp + a$fp)))
  areas <- dtp / (cases / unit) * ((dtp - log.term) / d)
  # no contribution without a new true positive (Table 3)
  sum(areas[dtp > 0])
}

# Area under the precision-recall-gain curve as a fraction: the trapezoids
# in precision-recall-gain space, where the interpolation is linear (Flach
# and Kull, 2015, Theorem 1), from a recall gain of 0 (section 3.3). A
# negative precision gain counts as a negative area.
# The whole curve, whatever the partial AUC of the curve.
roc_utils_auprg <- function(roc) {
  prg <- roc_utils_prg_points(roc_utils_unpercent(roc))
  heights <- (prg$precision.gain[-1] + prg$precision.gain[-nrow(prg)]) / 2
  sum(diff(prg$recall.gain) * heights)
}

# The points of the precision-recall-gain curve of a ROC curve, on its scale
# and along the curve from a recall gain of 0, where coords() interpolates a
# point: the curve is a straight line between its points (Flach and Kull,
# 2015, Theorem 1)
roc_utils_prg_points <- function(roc) {
  ret <- c("recall.gain", "precision.gain")
  points <- coords(roc_utils_bare_curve(roc), "all", ret = ret)
  # (without positive prediction the recall gain is -Inf)
  points <- rbind(points[points$recall.gain >= 0, ], coords(roc, 0, input = "recall.gain", ret = ret))
  # along the curve: the precision gain decreases at a given recall gain
  points[order(points$recall.gain, -points$precision.gain), ]
}

# The names of an area under the PR or PRG curve of class 'type', in the
# labels of roc.test
roc_utils_pr_labels <- function(type) {
  switch(type,
    aupr = list(area = "AUPR", curve = "PR"),
    auprg = list(area = "AUPRG", curve = "PRG")
  )
}

roc_utils_stop_if_pr_area <- function(x, fun) {
  if (inherits(x, c("aupr", "auprg"))) {
    stop(sprintf("'%s' cannot take an '%s' object for a ROC curve or its AUC.", fun, class(x)), call. = FALSE)
  }
}

# The curves of two areas under the PR or PRG curve of the same class (the
# 'type' of the value), as roc.test and cov compare them: paired ('paired'
# of the value) as ROC curves are, with 'na.action', and the positions of the
# observations of each patient in them ('pairing', roc_utils_pair).
roc_utils_pr_pair <- function(area1, area2, paired, fun, na.action = stats::na.pass) {
  type <- class(area1)
  if (!inherits(area2, type)) {
    stop(sprintf("'%s' compares an '%s' object with another '%s' object.", fun, type, type), call. = FALSE)
  }
  roc1 <- attr(area1, "roc")
  roc2 <- attr(area2, "roc")
  rocs.are.paired <- roc_utils_paired(roc1, roc2, paired, na.action)
  if (rocs.are.paired) {
    roc1 <- attr(rocs.are.paired, "roc1")
    roc2 <- attr(rocs.are.paired, "roc2")
  }
  list(roc1 = roc1, roc2 = roc2, paired = isTRUE(rocs.are.paired), pairing = attr(rocs.are.paired, "pairing"), type = type)
}
