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

coords <- function(...) {
  UseMethod("coords")
}

coords_special_x <- function(x, roc = NULL, keywords = c("all", "local maximas", "best", "precision-recall")) {
  if (!is.character(x) || length(x) != 1) {
    return(NA_character_)
  }
  ordered_roc <- !is.null(roc) && roc_utils_is_ordered_roc(roc)
  if (!ordered_roc) {
    return(match.arg(x, keywords))
  }
  # Ordered curve: exact keyword > exact level > unique keyword prefix > fall through.
  if (x %in% keywords) {
    if (x %in% levels(roc$thresholds)) {
      warning(sprintf(
        "'%s' is both a keyword and a threshold level; treating it as the keyword. Pass ordered(\"%s\", levels = levels(roc$predictor)) to select the level.",
        x, x
      ))
    }
    return(x)
  }
  if (x %in% levels(roc$thresholds)) {
    return(NA_character_)
  }
  matched <- pmatch(x, keywords)
  if (length(matched) == 1 && !is.na(matched)) {
    return(keywords[matched])
  }
  NA_character_
}


coords.auc <- function(auc,
                       ...) {
  roc <- roc_utils_curve_of_area(auc)
  roc$auc <- auc
  return(coords(roc, ...))
}

coords.smooth.roc <- function(smooth.roc,
                              x,
                              input,
                              ret = c("specificity", "sensitivity"),
                              ignore.partial.auc = FALSE,
                              as.list = FALSE,
                              drop = TRUE,
                              best.method = c("youden", "closest.topleft"),
                              best.weights = c(1, 0.5),
                              transpose = FALSE,
                              as.matrix = FALSE,
                              interpolate = c("linear", "conservative", "nearest"),
                              ...) {
  # make sure x was provided
  if (missing(x) || is.null(x) || (length(x) == 0 && !is.numeric(x))) {
    x <- "all"
  } else if (length(x) == 0 && is.numeric(x)) {
    stop("Numeric 'x' has length 0")
  }

  roc_utils_warn_deprecated_coords(
    !missing(drop) && drop, !missing(as.matrix) && as.matrix,
    transpose, !missing(as.list) && as.list
  )

  # match return
  ret <- roc_utils_match_coords_ret_args(ret, threshold = FALSE)
  interpolate <- match.arg(interpolate)

  if (is.character(x)) {
    x <- match.arg(x, c("all", "best")) # no thresholds in smoothed roc: only best or all are possible
    partial.auc <- attr(smooth.roc$auc, "partial.auc")

    if (x == "all") {
      # Pre-filter thresholds based on partial.auc
      if (is.null(smooth.roc$auc) || identical(partial.auc, FALSE) || ignore.partial.auc) {
        se <- smooth.roc$sensitivities
        sp <- smooth.roc$specificities
      } else {
        if (attr(smooth.roc$auc, "partial.auc.focus") == "sensitivity") {
          in.window <- roc_utils_partial_auc_window(smooth.roc$sensitivities, partial.auc)
          se <- smooth.roc$sensitivities[in.window]
          sp <- smooth.roc$specificities[in.window]
          partial.auc.limits <- attr(smooth.roc$auc, "partial.auc")
          if (!partial.auc.limits[1] %in% se) {
            se <- c(partial.auc.limits[1], se)
            sp <- c(coords(smooth.roc, x = partial.auc.limits[1], input = "sensitivity", ret = "specificity")[1, 1], sp)
          }
          if (!partial.auc.limits[2] %in% se) {
            se <- c(se, partial.auc.limits[2])
            sp <- c(sp, coords(smooth.roc, x = partial.auc.limits[2], input = "sensitivity", ret = "specificity")[1, 1])
          }
        } else {
          in.window <- roc_utils_partial_auc_window(smooth.roc$specificities, partial.auc)
          se <- smooth.roc$sensitivities[in.window]
          sp <- smooth.roc$specificities[in.window]
          partial.auc.limits <- attr(smooth.roc$auc, "partial.auc")
          if (!partial.auc.limits[1] %in% sp) {
            se <- c(se, coords(smooth.roc, x = partial.auc.limits[1], input = "specificity", ret = "sensitivity")[1, 1])
            sp <- c(sp, partial.auc.limits[1])
          }
          if (!partial.auc.limits[2] %in% sp) {
            se <- c(coords(smooth.roc, x = partial.auc.limits[2], input = "specificity", ret = "sensitivity")[1, 1], se)
            sp <- c(partial.auc.limits[2], sp)
          }
        }
      }
      if (length(se) == 0) {
        warning("No coordinates found, returning NULL. This is possibly caused by a too small partial AUC interval.")
        return(NULL)
      }

      if (any(!ret %in% c("specificity", "sensitivity"))) {
        # Deduce additional tn, tp, fn, fp, npv, ppv
        res <- roc_utils_calc_coords(smooth.roc, NA, se, sp, best.weights)
      } else {
        res <- data.frame(
          specificity = as.vector(sp),
          sensitivity = as.vector(se),
          stringsAsFactors = FALSE
        )
      }
    } else {
      # cheat: allow the user to pass "topleft"
      best.method <- match.arg(best.method[1], c("youden", "closest.topleft", "topleft"))
      if (best.method == "topleft") {
        best.method <- "closest.topleft"
      }
      optim.crit <- roc_utils_optim_crit(
        smooth.roc$sensitivities, smooth.roc$specificities,
        ifelse(smooth.roc$percent, 100, 1),
        best.weights, best.method
      )

      in.window <- roc_utils_in_partial_auc(smooth.roc, ignore.partial.auc)
      if (!any(in.window)) { # no point in the window: max() below would be -Inf
        warning("No coordinates found, returning NULL. This is possibly caused by a too small partial AUC interval.")
        return(NULL)
      }
      best <- in.window & optim.crit == max(optim.crit[in.window])
      se <- smooth.roc$sensitivities[best]
      sp <- smooth.roc$specificities[best]
      if (length(se) == 0) {
        warning("No coordinates found, returning NULL. This is possibly caused by a too small partial AUC interval.")
        return(NULL)
      }

      res <- roc_utils_calc_coords(smooth.roc, NA, se, sp, best.weights)
    }
  } else {
    # match input
    input <- roc_utils_match_coords_input_args(input, threshold = FALSE)

    # use coords.roc, without the deprecated arguments: they were handled at
    # the top of this function, and the result is formatted below
    smooth.roc$thresholds <- rep(NA, length(smooth.roc$specificities))
    res <- coords.roc(smooth.roc,
      x = x, input = input, ret = ret, drop = FALSE,
      best.weights = best.weights, interpolate = interpolate, ...
    )
  }

  if (as.list) {
    list <- roc_utils_coords_as_list(res, ret)
    if (drop == TRUE && length(x) == 1) {
      return(list[[1]])
    }
    return(list)
  } else if (transpose) {
    rownames(res) <- NULL
    return(t(res[, ret, drop = FALSE])[, , drop = drop])
  } else {
    if (missing(drop)) {
      drop <- FALSE
    }
    if (as.matrix) {
      res <- as.matrix(res[, ret, drop = FALSE])
    } else {
      res <- as.data.frame(res[, ret, drop = FALSE])
    }
    return(res[, , drop = drop])
  }
}

coords.roc <- function(roc,
                       x,
                       input = "threshold",
                       ret = c("threshold", "specificity", "sensitivity"),
                       ignore.partial.auc = FALSE,
                       as.list = FALSE,
                       drop = TRUE,
                       best.method = c("youden", "closest.topleft"),
                       best.weights = c(1, 0.5),
                       transpose = FALSE,
                       as.matrix = FALSE,
                       interpolate = c("linear", "conservative", "nearest"),
                       ...) {
  # make sure x was provided
  if (missing(x) || is.null(x) || (length(x) == 0 && !is.numeric(x))) {
    x <- "all"
  } else if (length(x) == 0 && is.numeric(x)) {
    stop("Numeric 'x' has length 0")
  }

  roc_utils_warn_deprecated_coords(
    !missing(drop) && drop, !missing(as.matrix) && as.matrix,
    transpose, !missing(as.list) && as.list
  )

  # match input
  input <- roc_utils_match_coords_input_args(input)
  interpolate <- match.arg(interpolate)
  # make sure the sort of roc is correct
  roc <- sort_roc(roc)

  special <- coords_special_x(x, roc = roc)
  if (identical(special, "precision-recall")) {
    roc_utils_stop_if_weighted(roc, "'x = \"precision-recall\"'")
    # match return
    if (missing(ret)) {
      ret <- c("recall", "precision")
    }
  }
  ret <- roc_utils_match_coords_ret_args(ret)
  if (!is.na(special)) {
    x <- special
    partial.auc <- attr(roc$auc, "partial.auc")
    if (x == "all" || x == "precision-recall") {
      # Pre-filter thresholds based on partial.auc
      if (is.null(roc$auc) || identical(partial.auc, FALSE) || ignore.partial.auc) {
        se <- roc$sensitivities
        sp <- roc$specificities
        thres <- roc$thresholds
      } else {
        if (attr(roc$auc, "partial.auc.focus") == "sensitivity") {
          in.window <- roc_utils_partial_auc_window(roc$sensitivities, partial.auc)
          se <- roc$sensitivities[in.window]
          sp <- roc$specificities[in.window]
          thres <- roc$thresholds[in.window]
          # if a limit is not exactly present in the curve, interpolate it
          upper <- roc_utils_interpolate_partial_auc_boundary(rev(roc$sensitivities), rev(roc$specificities), partial.auc[1])
          if (!is.null(upper)) {
            se <- c(upper$x, se)
            sp <- c(upper$y, sp)
            thres <- roc_utils_c_thresholds(roc_utils_na_thresholds(1L, roc$thresholds), thres)
          }
          lower <- roc_utils_interpolate_partial_auc_boundary(rev(roc$sensitivities), rev(roc$specificities), partial.auc[2])
          if (!is.null(lower)) {
            se <- c(se, lower$x)
            sp <- c(sp, lower$y)
            thres <- roc_utils_c_thresholds(thres, roc_utils_na_thresholds(1L, roc$thresholds))
          }
        } else {
          in.window <- roc_utils_partial_auc_window(roc$specificities, partial.auc)
          se <- roc$sensitivities[in.window]
          sp <- roc$specificities[in.window]
          thres <- roc$thresholds[in.window]
          # if a limit is not exactly present in the curve, interpolate it
          upper <- roc_utils_interpolate_partial_auc_boundary(roc$specificities, roc$sensitivities, partial.auc[1])
          if (!is.null(upper)) {
            se <- c(se, upper$y)
            sp <- c(sp, upper$x)
            thres <- roc_utils_c_thresholds(thres, roc_utils_na_thresholds(1L, roc$thresholds))
          }
          lower <- roc_utils_interpolate_partial_auc_boundary(roc$specificities, roc$sensitivities, partial.auc[2])
          if (!is.null(lower)) {
            se <- c(lower$y, se)
            sp <- c(lower$x, sp)
            thres <- roc_utils_c_thresholds(roc_utils_na_thresholds(1L, roc$thresholds), thres)
          }
        }
      }
      if (length(thres) == 0) {
        warning("No coordinates found, returning NULL. This is possibly caused by a too small partial AUC interval.")
        return(NULL)
      }
      res <- roc_utils_coords_basic(thres, sp, se)
      if (x == "precision-recall") {
        res <- roc_utils_interpolate_tp(roc, res)
      }
    } else if (x == "local maximas") {
      # Pre-filter thresholds based on partial.auc
      if (is.null(roc$auc) || identical(partial.auc, FALSE) || ignore.partial.auc) {
        se <- roc$sensitivities
        sp <- roc$specificities
        thres <- roc$thresholds
      } else {
        if (attr(roc$auc, "partial.auc.focus") == "sensitivity") {
          in.window <- roc_utils_partial_auc_window(roc$sensitivities, partial.auc)
          se <- roc$sensitivities[in.window]
          sp <- roc$specificities[in.window]
          thres <- roc$thresholds[in.window]
        } else {
          in.window <- roc_utils_partial_auc_window(roc$specificities, partial.auc)
          se <- roc$sensitivities[in.window]
          sp <- roc$specificities[in.window]
          thres <- roc$thresholds[in.window]
        }
      }
      if (length(thres) == 0) {
        warning("No coordinates found, returning NULL. This is possibly caused by a too small partial AUC interval.")
        return(NULL)
      }
      lm.idx <- roc_utils_max_thresholds_idx(thres,
        sp = sp, se = se,
        ncontrols = roc_utils_class_sizes(roc)[["controls"]], ncases = roc_utils_class_sizes(roc)[["cases"]],
        scale = ifelse(roc$percent, 100, 1), exact = roc_utils_has_counts(roc)
      )
      res <- roc_utils_coords_basic(thres[lm.idx], sp[lm.idx], se[lm.idx])
    } else { # x == "best"
      # cheat: allow the user to pass "topleft"
      best.method <- match.arg(best.method[1], c("youden", "closest.topleft", "topleft"))
      if (best.method == "topleft") {
        best.method <- "closest.topleft"
      }
      optim.crit <- roc_utils_optim_crit(
        roc$sensitivities, roc$specificities,
        ifelse(roc$percent, 100, 1),
        best.weights, best.method
      )

      # Filter thresholds based on partial.auc
      in.window <- roc_utils_in_partial_auc(roc, ignore.partial.auc)
      if (!any(in.window)) { # no point in the window: max() below would be -Inf
        warning("No coordinates found, returning NULL. This is possibly caused by a too small partial AUC interval.")
        return(NULL)
      }
      # Select on the exact criterion when there is one
      select.crit <- roc_utils_optim_crit_counts(roc, best.weights, best.method)
      if (is.null(select.crit)) {
        select.crit <- optim.crit
      }
      best <- in.window & select.crit == max(select.crit[in.window])
      se <- roc$sensitivities[best]
      sp <- roc$specificities[best]
      thres <- roc$thresholds[best]
      if (length(thres) == 0) {
        warning("No coordinates found, returning NULL. This is possibly caused by a too small partial AUC interval.")
        return(NULL)
      }
      res <- roc_utils_coords_basic(thres, sp, se)
    }
  } else if (input == "threshold") {
    roc_utils_check_legacy_ordered(roc)
    if (is.character(x) && !roc_utils_is_ordered_roc(roc)) {
      stop("'x' must be a numeric or one of \"all\", \"local maximas\", \"best\", \"precision-recall\".")
    }
    if (is.numeric(x) && roc_utils_is_ordered_roc(roc)) {
      stop("Numeric 'x' is not supported for ordered ROC thresholds. Pass the level as character or ordered.")
    }
    if (!(is.numeric(x) || is.character(x) || is.ordered(x))) {
      stop("'x' must be numeric, or a character/ordered threshold, or one of \"all\", \"local maximas\", \"best\", \"precision-recall\".")
    }
    thr_idx <- roc_utils_thr_idx(roc, x)
    thr_col <- if (roc_utils_is_ordered_roc(roc)) roc$thresholds[thr_idx] else x
    res <- roc_utils_coords_basic(thr_col, roc$specificities[thr_idx], roc$sensitivities[thr_idx])
  } else if (is.numeric(x)) {
    # Arbitrary coord given in input.
    # We could be tempted to use all_coords directly.
    # However any non monotone coordinate in ret will be inaccurate
    # when interpolated. Therefore it is safer to only interpolate
    # se and sp and re-calculate the remaining coords later.
    if (methods::is(roc, "smooth.roc")) {
      thr_template <- NA_real_
    } else {
      thr_template <- roc$thresholds
    }
    # Fill plain vectors, and build the data.frame once after the loop
    res.thr <- roc_utils_na_thresholds(length(x), thr_template)
    res.se <- res.sp <- rep(NA_real_, length(x))
    if (input %in% c("sensitivity", "specificity")) {
      # Shortcut slow roc_utils_calc_coords
      se <- roc$sensitivities
      sp <- roc$specificities
      if (methods::is(roc, "smooth.roc")) {
        thr <- roc_utils_na_thresholds(length(roc$sensitivities), NA_real_)
      } else {
        thr <- roc$thresholds
      }
      if (input == "sensitivity") {
        input_values <- se
      } else {
        input_values <- sp
      }
    } else {
      if (methods::is(roc, "smooth.roc")) {
        all_thr <- roc_utils_na_thresholds(length(roc$sensitivities), thr_template)
      } else {
        all_thr <- roc$thresholds
      }
      all_coords <- roc_utils_calc_coords(roc, all_thr, roc$sensitivities, roc$specificities, best.weights,
        exact = !methods::is(roc, "smooth.roc")
      )
      input_values <- all_coords[, input]
      se <- all_coords[, "sensitivity"]
      sp <- all_coords[, "specificity"]
      thr <- all_coords[, "threshold"]
    }
    for (i in seq_along(x)) {
      value <- x[i]
      if (is.na(value)) {
        next # Missing value: keep the NA row
      }
      if (value < min(input_values) || value > max(input_values)) {
        stop(sprintf(
          "Input %s (%s) not in range (%s-%s)", input, value,
          min(input_values), max(input_values)
        ))
      }

      if (interpolate == "conservative") {
        # The points that meet x, with the best other coordinate
        meets <- if (coord.higher.is.better[[input]]) input_values >= value else input_values <= value
        other <- if (coord.class[[input]] == "cases") sp else se
        idx <- which(meets & other == max(other[meets]))
      } else {
        idx <- which(input_values == value)
      }
      if (length(idx) == 0 && interpolate == "nearest") {
        below <- max(input_values[input_values < value])
        above <- min(input_values[input_values > value])
        mid <- roc_utils_input_midpoint(roc, input, below, above)
        # The nearest neighbour, or the one on the better side at the midpoint
        up <- if (value == mid) coord.higher.is.better[[input]] else value > mid
        idx <- which(input_values == if (up) above else below)
      }
      if (length(idx) > 1) {
        # More than one to pick from. Need to take the upper-left-most point.
        idx <- idx[which.max(se[idx] + sp[idx])]
      }
      if (length(idx) == 1) {
        # Exactly one to pick from
        res.thr[i] <- thr[idx]
        res.se[i] <- se[idx]
        res.sp[i] <- sp[idx]
      } else {
        # Need to interpolate
        if (coord.is.decreasing[input]) {
          idx.next <- match(TRUE, input_values < value)
        } else {
          idx.next <- match(TRUE, input_values > value)
        }
        if (input == "recall.gain") {
          # Not linear in the counts: interpolate at the sensitivity it denotes
          proportion <- (roc_utils_recall_gain_se(roc, value) - se[idx.next]) / (se[idx.next - 1] - se[idx.next])
        } else {
          proportion <- (value - input_values[idx.next]) / (input_values[idx.next - 1] - input_values[idx.next])
        }
        int.se <- se[idx.next] + proportion * (se[idx.next - 1] - se[idx.next])
        int.sp <- sp[idx.next] + proportion * (sp[idx.next - 1] - sp[idx.next])
        res.se[i] <- int.se
        res.sp[i] <- int.sp
      }
    }
    res <- roc_utils_coords_basic(res.thr, res.sp, res.se)
  } else {
    stop("'x' must be numeric, or a character/ordered threshold, or one of \"all\", \"local maximas\", \"best\", \"precision-recall\".")
  }

  if (any(!ret %in% colnames(res))) {
    # Deduce additional tn, tp, fn, fp, npv, ppv
    # Keep the row names (names of a threshold 'x'), if any
    res.rownames <- if (.row_names_info(res) > 0) rownames(res)
    # The rows with a threshold are points of the empirical curve
    res <- roc_utils_calc_coords(roc, res[, "threshold"], res[, "sensitivity"], res[, "specificity"], best.weights,
      exact = !methods::is(roc, "smooth.roc") & !is.na(res[, "threshold"])
    )
    if (!is.null(res.rownames)) {
      rownames(res) <- res.rownames
    }
    if (identical(special, "precision-recall")) {
      # Without any positive prediction the precision is 0 / 0: take its
      # limit, the precision of the next point of the curve
      scale <- ifelse(roc$percent, 100, 1)
      empty <- roc$sensitivities == 0 & roc$specificities == scale
      res.empty <- res$sensitivity == 0 & res$specificity == scale
      if (any(res.empty)) {
        limit <- c("ppv", "precision", "fdr", "1-ppv", "precision.gain")
        nxt <- max(which(!empty))
        res[res.empty, limit] <- roc_utils_calc_coords(roc, roc$thresholds[nxt], roc$sensitivities[nxt], roc$specificities[nxt],
          best.weights,
          exact = TRUE
        )[, limit]
      }
    }
  }

  if (as.list) {
    list <- roc_utils_coords_as_list(res, ret)
    if (drop == TRUE && length(x) == 1) {
      return(list[[1]])
    }
    return(list)
  } else if (transpose) {
    rownames(res) <- NULL
    return(t(res[, ret, drop = FALSE])[, , drop = drop])
  } else {
    # HACK:
    # We need an exception for r4lineups that will keep the old drop = TRUE
    # behavior, until r4lineups gets updated. This is an ugly hack but allows
    # us to switch to a better drop = FALSE for everyone else
    if (missing(drop)) {
      if (sys.nframe() > 2 &&
        length(deparse(sys.call(-2))) == 1 &&
        deparse(sys.call(-2)) == "make_rocdata(df_confacc)" &&
        length(deparse(sys.call(-1))) == 1 && (
        deparse(sys.call(-1)) == 'coords(rocobj, "all", ret = c("tp"))' ||
          deparse(sys.call(-1)) == 'coords(rocobj, "all", ret = "fp")'
      )) {
        # We're in r4lineups
        drop <- TRUE
      } else {
        drop <- FALSE
      }
    }
    if (as.matrix) {
      res <- as.matrix(res[, ret, drop = FALSE])
    } else {
      res <- as.data.frame(res[, ret, drop = FALSE])
    }
    return(res[, , drop = drop])
  }
}

# One list per row of the coords data.frame, keeping the column types (an
# ordered threshold stays a factor, the coordinates stay numeric). Going
# through a matrix (t()) turned everything into character for ordered curves.
roc_utils_coords_as_list <- function(res, ret) {
  res <- res[, ret, drop = FALSE]
  list <- lapply(seq_len(nrow(res)), function(i) as.list(res[i, , drop = FALSE]))
  # same names as apply() over the columns of t(res) gave
  names(list) <- rownames(as.matrix(res))
  list
}
