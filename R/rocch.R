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

rocch <- function(x, ...) {
  UseMethod("rocch")
}

rocch.roc <- function(x, ret = c("threshold", "specificity", "sensitivity"), ...) {
  chkDots(...)
  coords(x, "convex hull", ret = roc_utils_match_coords_ret_args(ret, call = sys.call(-1)))
}

rocch.auc <- function(x, ret = c("threshold", "specificity", "sensitivity"), ...) {
  chkDots(...)
  rocch(roc_utils_with_auc(x), ret = roc_utils_match_coords_ret_args(ret, call = sys.call(-1)))
}

rocch.smooth.roc <- function(x, ...) {
  stop("'rocch' is not available for smoothed ROC curves, which have no thresholds.", call. = FALSE)
}

rocch.multiclass.roc <- rocch.mv.multiclass.roc <- rocch.multiclass.auc <- rocch.mv.multiclass.auc <- multiclass_not_available("rocch")

rocch.list <- function(x, ret = c("threshold", "specificity", "sensitivity"), ...) {
  chkDots(...)
  if (length(x) == 0) {
    stop("'x' must contain at least one ROC curve.", call. = FALSE)
  }
  if (!all(vapply(x, inherits, logical(1), c("roc", "smooth.roc", "auc")))) {
    stop("All the elements of 'x' must be 'roc' or 'auc' objects.", call. = FALSE)
  }
  ret <- roc_utils_match_coords_ret_args(ret, call = sys.call(-1))
  x <- ggroc_name_list(x, "x")
  curves <- lapply(x, function(curve) if (inherits(curve, "auc")) roc_utils_curve_of_area(curve) else curve)
  percent <- vapply(curves, function(curve) curve$percent, logical(1))
  if (length(unique(percent)) > 1) {
    stop("The ROC curves must all have the same 'percent'.", call. = FALSE)
  }
  # A vertex of the joint hull is a vertex of the hull of its own curve
  vertices <- lapply(x, rocch, ret = union(c("specificity", "sensitivity"), ret))
  name <- names(x)
  found <- !vapply(vertices, is.null, logical(1)) # NULL: no point in a partial AUC
  if (!any(found)) {
    return(NULL)
  }
  vertices <- vertices[found]
  curves <- curves[found]
  name <- name[found]
  sizes <- vapply(curves, roc_utils_class_sizes, numeric(2))
  points <- do.call(rbind, lapply(vertices, function(v) v[c("specificity", "sensitivity")]))
  # The hull of the vertices: exact on the counts when the curves share their
  # class sizes, otherwise in floating point
  on.hull <- roc_utils_max_thresholds_idx(seq_len(nrow(points)),
    sp = points$specificity, se = points$sensitivity,
    ncontrols = sizes[1, 1], ncases = sizes[2, 1], scale = ifelse(percent[1], 100, 1),
    exact = all(sizes == sizes[, 1]) && all(vapply(curves, roc_utils_has_counts, logical(1))),
    hull = TRUE
  )
  res <- data.frame(curve = rep(name, vapply(vertices, nrow, integer(1))), stringsAsFactors = FALSE)
  for (col in ret) {
    res[[col]] <- if (col == "threshold") {
      rocch_thresholds(lapply(vertices, `[[`, "threshold"))
    } else {
      unlist(lapply(vertices, `[[`, col), use.names = FALSE)
    }
  }
  res <- res[on.hull, , drop = FALSE][order(points$specificity[on.hull]), , drop = FALSE]
  rownames(res) <- NULL
  res
}

# The thresholds of several curves in one column: numeric, or ordered with
# the levels the curves share, or else a list.
rocch_thresholds <- function(thresholds) {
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
