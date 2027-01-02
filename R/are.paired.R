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

are.paired <- function(...) {
  UseMethod("are.paired")
}

are.paired.auc <- function(roc1, roc2, ...) {
  return(are.paired.roc(roc1, roc2, ...))
}

are.paired.aupr <- are.paired.auprg <- are.paired.auc

are.paired.clustered.roc <- are.paired.clustered.auc <- are.paired.auc

are.paired.smooth.roc <- function(roc1, roc2, ...) {
  return(are.paired.roc(roc1, roc2, ...))
}

are.paired.clustered.smooth.roc <- are.paired.smooth.roc

are.paired.roc <- function(roc1, roc2,
                           return.paired.rocs = FALSE,
                           reuse.auc = TRUE, reuse.ci = FALSE, reuse.smooth = TRUE,
                           ...) {
  if (is_multiclass(roc1) || is_multiclass(roc2)) {
    return(FALSE)
  }
  # roc1 too: with named arguments the generic can dispatch on roc2
  for (arg in c("roc1", "roc2")) {
    if (!roc_utils_is_curve(get(arg)) && !roc_utils_is_area(get(arg))) {
      stop(sprintf("'%s' must be an object of class 'roc', 'smooth.roc', 'auc', 'aupr' or 'auprg'.", arg), call. = FALSE)
    }
  }
  if (!is.logical(return.paired.rocs) || length(return.paired.rocs) != 1) {
    stop("'return.paired.rocs' must be either TRUE or FALSE.")
  }
  paired <- roc_utils_can_pair(roc1, roc2, given.only = TRUE)
  attributes(paired) <- NULL
  if (paired && return.paired.rocs) {
    rocs <- are_paired_rocs(list(roc1, roc2), reuse.auc, reuse.ci, reuse.smooth)
    attr(paired, "roc1") <- rocs[[1]]
    attr(paired, "roc2") <- rocs[[2]]
  }
  paired
}

# The curves of the superseded are.paired(return.paired.rocs = TRUE): paired
# on the patients of both (roc_utils_pair), with the smoothing of the input
# curves (reuse.smooth), the specification of their AUC (reuse.auc) and the
# arguments of their CI (reuse.ci). Without reuse.smooth, the empirical curve
# of a smoothed curve, with its AUC specification and CI arguments.
are_paired_rocs <- function(rocs, reuse.auc, reuse.ci, reuse.smooth) {
  # 'roc' with the AUC specification (reuse.auc) and the CI computed again
  # with the arguments (reuse.ci) of 'source': the input curve, or the
  # smoothed curve for its empirical curve (whose AUC and CI are not stored).
  # Otherwise 'roc' has no AUC.
  with.auc <- function(roc, source) {
    if (!is.null(roc)) {
      roc$auc <- NULL
      if (reuse.auc && !is.null(source$auc)) {
        roc$auc <- roc_utils_reuse_auc(roc, source$auc)
      }
    }
    roc
  }
  with.ci <- function(roc, source) {
    if (reuse.ci && !is.null(roc) && !is.null(source$ci)) {
      # The arguments of the CI: not its stored area (the area of 'roc' is
      # computed again), nor its names and class
      args <- attributes(source$ci)
      args[vapply(args, roc_utils_is_area, logical(1))] <- NULL
      args$roc <- args$names <- args$class <- NULL
      roc$ci <- do.call(class(source$ci)[1], c(list(roc), args))
    }
    roc
  }
  inputs <- lapply(rocs, function(x) if (roc_utils_is_area(x)) roc_utils_curve_of_area(x) else x)
  pair <- roc_utils_pair(lapply(inputs, roc_utils_empirical_curve), stats::na.omit)
  lapply(seq_along(rocs), function(i) {
    smoothed <- if (roc_utils_is_smoothed(inputs[[i]])) inputs[[i]]
    curve <- pair$rocs[[i]]
    # the curve of the AUC and CI to reuse: the input curve
    source <- if (is.null(smoothed)) roc_utils_empirical_curve(inputs[[i]]) else smoothed
    if (!pair$rebuilt) {
      curve <- if (is.null(smoothed)) curve else if (reuse.smooth) smoothed else with.ci(with.auc(curve, smoothed), smoothed)
    } else {
      if (!is.null(smoothed) && reuse.smooth) {
        curve <- roc_utils_resmooth_as(curve, smoothed)
      }
      curve <- with.ci(with.auc(curve, source), source)
    }
    if (reuse.auc) roc_utils_take_auc(curve, rocs[[i]]) else curve
  })
}

# Whether two curves can be paired: same levels, same response and same case
# weights. Curves that differ only by their weights give FALSE with an
# attribute "different.weights", for the warning of roc_utils_paired(). The
# clusters of clustered curves must be the same too. If they are not, but have
# some clusters in common, or if a single curve is clustered, the curves are
# not paired but perhaps not independent either: FALSE with an attribute
# "unclear", the error of roc_utils_paired() unless the user decides. With
# given.only (are.paired), the response must have been given: curves built
# from 'controls' and 'cases' of the same sizes can be paired, but nothing
# tells that they hold the same patients. Clustered curves without a common
# cluster are not paired, except in a list (in.list) if they are of the same
# data: each can be paired with the other curves.
roc_utils_can_pair <- function(roc1, roc2, given.only, in.list = FALSE) {
  roc1 <- roc_utils_empirical_curve(roc1)
  roc2 <- roc_utils_empirical_curve(roc2)
  if (given.only && (isFALSE(roc1$response.given) || isFALSE(roc2$response.given))) {
    return(FALSE)
  }
  if (is.null(roc1$cluster) != is.null(roc2$cluster)) {
    return(structure(FALSE, unclear = roc_utils_unclear_single_cluster))
  }
  clusters <- roc_utils_comparable_clusters(list(roc1, roc2))
  original.clusters <- roc_utils_comparable_clusters(list(roc1, roc2), "original.cluster")
  common <- any(clusters[[1]] %in% clusters[[2]])
  if (!is.null(roc1$cluster) && !common && !in.list) {
    return(FALSE)
  }
  unpaired <- if (common) structure(FALSE, unclear = roc_utils_unclear_clusters) else FALSE
  # Compare them as character: levels given explicitly are stored as given
  # (numeric, factor...) while the default levels are character
  if (!identical(as.character(roc1$levels), as.character(roc2$levels))) {
    return(unpaired)
  }
  # The same observations, or the same original response (with NAs and
  # response not in levels): curves that lost different observations to
  # missing values are paired on the rows of the response (roc_utils_pair).
  # Ignore the names (of a named response).
  same.observations <- roc_utils_same_observations(roc1, roc2) && identical(clusters[[1]], clusters[[2]])
  if (!same.observations &&
    !(identical(unname(roc1$original.response), unname(roc2$original.response)) &&
      identical(original.clusters[[1]], original.clusters[[2]]))) {
    return(unpaired)
  }
  if (!identical(as.numeric(roc1$original.weights), as.numeric(roc2$original.weights))) {
    return(structure(FALSE, different.weights = TRUE))
  }
  TRUE
}

# The empirical curve of a curve, smoothed curve or area (NULL for a curve
# built from densities)
roc_utils_empirical_curve <- function(x) {
  if (roc_utils_is_area(x)) {
    x <- roc_utils_curve_of_area(x)
  }
  if (roc_utils_is_smoothed(x)) attr(x, "roc") else x
}

# The rows of the original response of the controls and of the cases of
# 'roc', in the order of roc$controls and roc$cases (as roc.default selects
# them)
roc_utils_observation_rows <- function(roc) {
  response <- roc$original.response
  in.curve <- !is.na(response) & !is.na(roc$original.predictor)
  if (!is.null(roc$original.weights)) {
    in.curve <- in.curve & !is.na(roc$original.weights) & roc$original.weights > 0
  }
  rows <- list(
    controls = which(in.curve & response %in% roc$levels[1]),
    cases = which(in.curve & response %in% roc$levels[2])
  )
  if (length(rows$controls) != length(roc$controls) || length(rows$cases) != length(roc$cases)) {
    roc_utils_bug("the observations of the curve do not match its data", roc = roc)
  }
  rows
}

# The observations of the empirical curves 'curves', which can be paired:
# for each patient (row), whether it is a case, and its position in the
# controls or cases of each curve (NA if the curve lacks it). Curves with the
# same observations as the first one have its positions; the others are
# matched on the rows of their original response, identical to that of the
# first one (roc_utils_can_pair).
roc_utils_match_observations <- function(curves) {
  same <- vapply(curves, roc_utils_same_observations, logical(1), roc1 = curves[[1]])
  if (all(same)) {
    n <- c(length(curves[[1]]$controls), length(curves[[1]]$cases))
    case <- rep(c(FALSE, TRUE), n)
    positions <- rep(list(c(seq_len(n[1]), seq_len(n[2]))), length(curves))
  } else {
    positions.of <- function(curve) {
      rows <- roc_utils_observation_rows(curve)
      position <- rep(NA_integer_, length(curve$original.response))
      position[rows$controls] <- seq_along(rows$controls)
      position[rows$cases] <- seq_along(rows$cases)
      position
    }
    first <- positions.of(curves[[1]])
    positions <- lapply(seq_along(curves), function(i) {
      if (i == 1 || (same[i] && !identical(unname(curves[[i]]$original.response), unname(curves[[1]]$original.response)))) {
        first
      } else {
        positions.of(curves[[i]])
      }
    })
    case <- curves[[1]]$original.response %in% curves[[1]]$levels[2]
    present <- Reduce(`|`, lapply(positions, Negate(is.na)))
    positions <- lapply(positions, `[`, present)
    case <- case[present]
  }
  names(positions) <- seq_along(curves)
  data.frame(.case = case, positions, check.names = FALSE)
}

# The empirical curves 'curves' (which can be paired) paired on the
# observations that 'na.action' keeps: stats::na.pass keeps them all,
# stats::na.omit those of the patients in every curve. If a curve lost
# observations, every curve is built again on those left (rebuilt = TRUE), as
# a plain curve with the data of the input curve. Returns the curves, and for
# the cases and the controls a matrix of their positions in the cases or
# controls of each curve (a row per patient, NA where the curve lacks it).
roc_utils_pair <- function(curves, na.action) {
  observations <- na.action(roc_utils_match_observations(curves))
  case <- observations$.case
  positions <- unname(as.matrix(observations[-1]))
  storage.mode(positions) <- "integer"
  # If a curve lost observations, all the curves are built again, so that
  # they can be paired again
  lost <- any(vapply(seq_along(curves), function(i) {
    sum(!is.na(positions[, i])) < length(curves[[i]]$controls) + length(curves[[i]]$cases)
  }, logical(1)))
  if (lost) {
    if (all(case) || !any(case)) {
      stop(sprintf("No %s left in the paired curves by 'paired.na.action'.", if (any(case)) "control" else "case"), call. = FALSE)
    }
    # The rows of the original response that each curve keeps. The curves
    # that share the response of the first one are built again on the rows
    # any of them keeps, each without those it does not keep (missing
    # predictor), so that their responses stay identical.
    keep <- lapply(seq_along(curves), function(i) {
      rows <- roc_utils_observation_rows(curves[[i]])
      sort(c(rows$controls[stats::na.omit(positions[!case, i])], rows$cases[stats::na.omit(positions[case, i])]))
    })
    shared <- vapply(curves, function(curve) {
      identical(unname(curve$original.response), unname(curves[[1]]$original.response))
    }, logical(1))
    shared.rows <- sort(unique(unlist(keep[shared])))
  }
  paired <- if (!lost) {
    curves
  } else {
    lapply(seq_along(curves), function(i) {
      curve <- curves[[i]]
      rows <- if (shared[i]) shared.rows else keep[[i]]
      predictor <- curve$original.predictor
      predictor[setdiff(rows, keep[[i]])] <- NA
      build <- if (is.null(curve$cluster)) {
        function(...) roc(..., weights = curve$original.weights[rows])
      } else {
        function(...) clustered_roc(..., cluster = curve$original.cluster[rows])
      }
      rebuilt <- build(curve$original.response[rows], predictor[rows],
        levels = curve$levels, percent = curve$percent, na.rm = TRUE, direction = curve$direction
      )
      # Print the data as the input curve, not as the expressions above
      for (field in c("call", "predictor.name", "response.name", "response.given")) {
        rebuilt[[field]] <- curve[[field]]
      }
      rebuilt
    })
  }
  # The positions in the curves built again: their rank among those kept
  if (lost) {
    for (i in seq_along(curves)) {
      for (class in list(!case, case)) {
        kept <- positions[class, i]
        positions[class, i] <- match(kept, sort(kept))
      }
    }
  }
  list(rocs = paired, cases = positions[case, , drop = FALSE], controls = positions[!case, , drop = FALSE], rebuilt = lost)
}

# The curves 'rocs' of roc.test, cov and power.roc.test (curves, smoothed
# curves or areas, which can be paired) paired with 'na.action'
# (roc_utils_pair). Curves built again are smoothed again as their input
# curve, with the specification of its AUC, and the curve of an auc holds
# this auc.
roc_utils_pair_inputs <- function(rocs, na.action) {
  inputs <- lapply(rocs, function(x) if (roc_utils_is_area(x)) roc_utils_curve_of_area(x) else x)
  pair <- roc_utils_pair(lapply(inputs, roc_utils_empirical_curve), na.action)
  if (pair$rebuilt) {
    inputs <- lapply(seq_along(inputs), function(i) {
      curve <- pair$rocs[[i]]
      if (roc_utils_is_smoothed(inputs[[i]])) {
        curve <- roc_utils_resmooth_as(curve, inputs[[i]])
      }
      curve$auc <- if (!is.null(inputs[[i]]$auc)) roc_utils_reuse_auc(curve, inputs[[i]]$auc)
      curve
    })
  }
  pair$rocs <- mapply(roc_utils_take_auc, inputs, rocs, SIMPLIFY = FALSE)
  pair
}

# The curve of an auc given as input holds this auc, computed again if the
# curve is not the one it holds, as in ci.auc.auc
roc_utils_take_auc <- function(roc, auc) {
  if (roc_utils_is_auc(auc) && !is.null(roc)) {
    roc$auc <- if (identical(roc, attr(auc, "roc"))) auc else roc_utils_reuse_auc(roc, auc)
  }
  roc
}

# The AUC of 'roc' with the specification of 'auc'
roc_utils_reuse_auc <- function(roc, auc) {
  args <- attributes(auc)
  args$roc <- NULL
  do.call("auc", c(list(roc), args))
}

# Whether two curves hold the same observations: paired without re-pairing.
# Without a given response there is no na.action: if such a curve lost
# observations, compare the positions of the missing values.
roc_utils_same_observations <- function(roc1, roc2) {
  lost <- (isFALSE(roc1$response.given) && anyNA(roc1$original.predictor)) ||
    (isFALSE(roc2$response.given) && anyNA(roc2$original.predictor))
  same.missing <- !lost ||
    identical(unname(is.na(roc1$original.predictor)), unname(is.na(roc2$original.predictor)))
  if (identical(unname(roc1$response), unname(roc2$response)) && same.missing) {
    return(TRUE)
  }
  # Only one curve has a given response, with its na.action: the same rows of
  # the same data were dropped
  identical(as.vector(roc1$response), as.vector(roc2$response)) &&
    identical(unname(roc1$original.response), unname(roc2$original.response)) &&
    identical(unname(is.na(roc1$original.predictor)), unname(is.na(roc2$original.predictor)))
}

roc_utils_different_weights <- paste(
  "ROC curves with different observation weights are not paired.",
  "Use 'paired = FALSE' to compare them as unpaired."
)

roc_utils_unclear_clusters <- paste(
  "The ROC curves have clusters in common, but not the same observations: they are neither paired nor independent.",
  "Use 'paired = FALSE' if the clusters are different although they have the same names."
)

roc_utils_unclear_single_cluster <- paste(
  "Only one of the ROC curves is clustered: they cannot be paired.",
  "Use 'paired = FALSE' if they hold different patients, or build both with 'clustered_roc'."
)

roc_utils_paired_different_weights <- "'paired = TRUE' cannot be applied to ROC curves with different observation weights."

roc_utils_not_paired_automatically <- paste(
  "ROC curves built from 'controls' and 'cases' are not paired automatically.",
  "Use 'paired = TRUE' if they hold the same patients in the same order, or 'paired = FALSE' if they do not."
)

# The curves paired on the patients they both hold (stats::na.omit), as a
# list: for the methods that need both observations of every patient
roc_utils_complete_pair <- function(roc1, roc2) {
  roc_utils_pair_inputs(list(roc1, roc2), stats::na.omit)$rocs
}

# The pairing decision of roc.test, cov and power.roc.test:
# - paired = TRUE requires curves that can be paired (roc_utils_can_pair);
# - paired = FALSE treats the curves as unpaired;
# - paired = NULL detects it with are.paired() and tells the decision, with a
#   warning for the curves that can be paired but have no given response, and
#   an error for clustered curves that are not clearly unpaired.
# Returns TRUE with the curves in attributes "roc1" and "roc2" (the curve of
# an auc with its AUC), paired with 'na.action' (roc_utils_pair: built again
# if it removes patients), and the positions of the observations of each
# patient in them in "pairing", or FALSE.
roc_utils_paired <- function(roc1, roc2, paired, na.action = stats::na.pass) {
  paired <- roc_utils_check_paired(paired)
  if (!is.null(paired) && !paired) {
    return(FALSE)
  }
  can.pair <- roc_utils_can_pair(roc1, roc2, given.only = FALSE)
  # TRUE with the curves, and the positions of the observations of each
  # patient in them (partially paired)
  with.curves <- function() {
    pair <- roc_utils_pair_inputs(list(roc1, roc2), na.action)
    structure(TRUE, roc1 = pair$rocs[[1]], roc2 = pair$rocs[[2]], pairing = pair[c("cases", "controls")])
  }
  if (!is.null(paired)) {
    if (isTRUE(attr(can.pair, "different.weights"))) {
      stop(simpleError(roc_utils_paired_different_weights, sys.call(-1)))
    }
    if (!can.pair) {
      stop(simpleError("'paired = TRUE' cannot be applied to unpaired ROC curves.", sys.call(-1)))
    }
    return(with.curves())
  }
  if (!is.null(attr(can.pair, "unclear"))) {
    stop(simpleError(attr(can.pair, "unclear"), sys.call(-1)))
  }
  if (isTRUE(attr(can.pair, "different.weights"))) {
    warning(simpleWarning(roc_utils_different_weights, sys.call(-1)))
    return(FALSE)
  }
  if (can.pair && !are.paired(roc1, roc2)) {
    warning(simpleWarning(roc_utils_not_paired_automatically, sys.call(-1)))
    return(FALSE)
  }
  message(sprintf("Setting paired: %s", isTRUE(can.pair)))
  if (can.pair) with.curves() else can.pair
}

# 'paired.na.action' as a function. NULL: stats::na.omit if the curves must be
# 'complete' (the unbiased method, and DeLong's with clustered curves, do not
# support partially paired curves), with a message if it removes observations;
# stats::na.pass otherwise.
roc_utils_check_paired_na_action <- function(paired.na.action, complete = FALSE) {
  if (is.null(paired.na.action)) {
    if (!complete) {
      return(stats::na.pass)
    }
    return(function(object) {
      kept <- stats::na.omit(object)
      if (nrow(kept) < nrow(object)) {
        message(sprintf("Setting paired.na.action: na.omit (%d of %d observations in every curve)", nrow(kept), nrow(object)))
      }
      kept
    })
  }
  tryCatch(match.fun(paired.na.action), error = function(e) {
    stop("'paired.na.action' must be NULL, a function, or the name of a function, such as na.pass or na.omit.", call. = FALSE)
  })
}

# Whether 'method', as given to a list method before roc_utils_list_method
# checks it, is the unbiased method (an abbreviation of "unbiased")
roc_utils_is_unbiased <- function(method) {
  is.character(method) && length(method) == 1 && !is.na(method) && nzchar(method) && startsWith("unbiased", method)
}

# 'paired' as TRUE, FALSE or NULL
roc_utils_check_paired <- function(paired) {
  if (!is.null(paired) && (length(paired) != 1 || is.na(as.logical(paired)))) {
    stop("'paired' must be TRUE, FALSE or NULL.", call. = FALSE)
  }
  if (!is.null(paired)) as.logical(paired)
}

# The same decision for a list of curves (roc.test.list, cov.list), which are
# paired if every two of them are. Curves of which only some can be paired
# are unpaired, with a warning. Returns TRUE or FALSE.
roc_utils_paired_list <- function(rocs, paired) {
  paired <- roc_utils_check_paired(paired)
  if (!is.null(paired) && !paired) {
    return(FALSE)
  }
  # Without any common cluster, clustered curves are unpaired, as two curves
  # are. Otherwise those without one can still be paired with the others.
  clusters <- lapply(roc_utils_comparable_clusters(lapply(rocs, roc_utils_empirical_curve)), unique)
  common <- anyDuplicated(unlist(clusters)) > 0
  every.pair <- function(given.only) {
    unlist(lapply(seq_along(rocs)[-1], function(j) {
      vapply(seq_len(j - 1), function(i) {
        can.pair <- roc_utils_can_pair(rocs[[i]], rocs[[j]], given.only = given.only, in.list = common)
        if (is.null(paired) && !is.null(attr(can.pair, "unclear"))) {
          stop(attr(can.pair, "unclear"), call. = FALSE)
        }
        # 1 if they can be paired, NA if only their observation weights differ
        if (isTRUE(attr(can.pair, "different.weights"))) NA_integer_ else as.integer(isTRUE(can.pair))
      }, integer(1))
    }))
  }
  can.pair <- every.pair(given.only = FALSE)
  different.weights <- anyNA(can.pair)
  can.pair <- can.pair %in% 1L
  if (!is.null(paired)) {
    if (different.weights) {
      stop(roc_utils_paired_different_weights, call. = FALSE)
    }
    if (!all(can.pair)) {
      stop("'paired = TRUE' cannot be applied to unpaired ROC curves.", call. = FALSE)
    }
    return(TRUE)
  }
  if (different.weights) {
    warning(roc_utils_different_weights, call. = FALSE)
    return(FALSE)
  }
  if (any(can.pair) && !all(can.pair)) {
    warning("Only some of the ROC curves are paired: they are all treated as unpaired.", call. = FALSE)
    return(FALSE)
  }
  if (all(can.pair) && !all(every.pair(given.only = TRUE) %in% 1L)) {
    warning(roc_utils_not_paired_automatically, call. = FALSE)
    return(FALSE)
  }
  message(sprintf("Setting paired: %s", all(can.pair)))
  all(can.pair)
}
