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

# The ROC convex hull (Provost and Fawcett, 2001) of one or several curves

roc_convex_hull <- function(x, ...) {
  UseMethod("roc_convex_hull")
}

roc_convex_hull.roc <- function(x, ret = c("threshold", "specificity", "sensitivity"), ...) {
  chkDots(...)
  ret <- roc_utils_match_coords_ret_args(ret, call = sys.call(-1))
  coords(x, "convex hull", ret = ret)
}

roc_convex_hull.auc <- function(x, ret = c("threshold", "specificity", "sensitivity"), ...) {
  chkDots(...)
  ret <- roc_utils_match_coords_ret_args(ret, call = sys.call(-1))
  roc_convex_hull(roc_utils_with_auc(x), ret = ret)
}

roc_convex_hull.clustered.roc <- roc_convex_hull.roc
roc_convex_hull.clustered.auc <- roc_convex_hull.auc

roc_convex_hull.list <- function(x, ret = c("threshold", "specificity", "sensitivity"), ...) {
  chkDots(...)
  if (length(x) == 0) {
    stop("'x' must contain at least one ROC curve.", call. = FALSE)
  }
  curves <- lapply(x, function(curve) if (roc_utils_is_auc(curve)) roc_utils_curve_of_area(curve) else curve)
  if (!all(vapply(curves, roc_utils_is_empirical, logical(1)))) {
    stop("All the elements of 'x' must be 'roc' curves or their 'auc'.", call. = FALSE)
  }
  ret <- roc_utils_match_coords_ret_args(ret, call = sys.call(-1))
  x <- ggroc_name_list(x, "x")
  percent <- vapply(curves, function(curve) curve$percent, logical(1))
  if (length(unique(percent)) > 1) {
    stop("The ROC curves must all have the same 'percent'.", call. = FALSE)
  }
  # A vertex of the joint hull is a vertex of the hull of its own curve
  vertices <- lapply(x, roc_convex_hull, ret = union(c("specificity", "sensitivity"), ret))
  name <- names(x)
  found <- !vapply(vertices, is.null, logical(1)) # NULL: no point in a partial AUC
  if (!any(found)) {
    return(NULL)
  }
  vertices <- vertices[found]
  curves <- curves[found]
  name <- name[found]
  points <- do.call(rbind, lapply(vertices, function(v) v[c("specificity", "sensitivity")]))
  # The hull of the vertices: exact on the counts scaled to the least common
  # multiples of the class sizes, as long as the cross products of
  # roc_utils_hull_idx and the rounding of the counts are exact in doubles;
  # otherwise in floating point
  sizes <- vapply(curves, roc_utils_class_sizes, numeric(2))
  counts <- all(vapply(curves, roc_utils_has_counts, logical(1)))
  ncontrols <- if (counts) roc_convex_hull_lcm(sizes["controls", ]) else Inf
  ncases <- if (counts) roc_convex_hull_lcm(sizes["cases", ]) else Inf
  on.hull <- roc_utils_max_thresholds_idx(seq_len(nrow(points)),
    sp = points$specificity, se = points$sensitivity,
    ncontrols = ncontrols, ncases = ncases, scale = if (percent[1]) 100 else 1,
    exact = (ncontrols + 1) * (ncases + 1) <= 2^52,
    hull = TRUE
  )
  res <- data.frame(curve = rep(name, vapply(vertices, nrow, integer(1))), stringsAsFactors = FALSE)
  for (col in ret) {
    res[[col]] <- if (col == "threshold") {
      roc_convex_hull_thresholds(lapply(vertices, `[[`, "threshold"))
    } else {
      unlist(lapply(vertices, `[[`, col), use.names = FALSE)
    }
  }
  res <- res[on.hull, , drop = FALSE][order(points$specificity[on.hull]), , drop = FALSE]
  rownames(res) <- NULL
  res
}

# The least common multiple of whole numbers, exact up to 2^52, and otherwise
# a value above 2^52 (Inf once a partial result is above it)
roc_convex_hull_lcm <- function(x) {
  Reduce(function(a, b) {
    if (a > 2^52) {
      return(Inf)
    }
    gcd <- a
    rest <- b
    while (rest > 0) {
      remainder <- gcd %% rest
      gcd <- rest
      rest <- remainder
    }
    a / gcd * b
  }, x)
}

# The thresholds of several curves in one column: numeric, or ordered with
# the levels the curves share, or else a list.
roc_convex_hull_thresholds <- function(thresholds) {
  if (all(vapply(thresholds, is.numeric, logical(1)))) {
    return(unlist(thresholds, use.names = FALSE))
  }
  if (all(vapply(thresholds, is.ordered, logical(1)))) {
    lv <- levels(thresholds[[1]])
    if (all(vapply(thresholds, function(t) identical(levels(t), lv), logical(1)))) {
      return(ordered(unlist(lapply(thresholds, as.character), use.names = FALSE), levels = lv))
    }
  }
  I(unlist(lapply(thresholds, as.list), recursive = FALSE, use.names = FALSE))
}
