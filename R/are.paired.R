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

are.paired.smooth.roc <- function(roc1, roc2, ...) {
  return(are.paired.roc(roc1, roc2, ...))
}

are.paired.roc <- function(roc1, roc2,
                           return.paired.rocs = FALSE,
                           reuse.auc = TRUE, reuse.ci = FALSE, reuse.smooth = TRUE,
                           ...) {
  if (is_multiclass(roc1) || is_multiclass(roc2)) {
    return(FALSE)
  }
  # roc1 too: with named arguments the generic can dispatch on roc2
  for (arg in c("roc1", "roc2")) {
    if (!inherits(get(arg), c("roc", "smooth.roc", "auc", "aupr", "auprg"))) {
      stop(sprintf("'%s' must be an object of class 'roc', 'smooth.roc', 'auc', 'aupr' or 'auprg'.", arg), call. = FALSE)
    }
  }
  paired <- roc_utils_can_pair(roc1, roc2, return.paired.rocs, reuse.auc, reuse.ci, reuse.smooth, given.only = TRUE)
  attr(paired, "different.weights") <- NULL
  paired
}

# Whether two curves can be paired: same levels, same response and same case
# weights. Curves that differ only by their weights give FALSE with an
# attribute "different.weights", for the warning of roc_utils_paired(). With
# given.only (are.paired), the response must have been given: curves built
# from 'controls' and 'cases' of the same sizes can be paired, but nothing
# tells that they hold the same patients.
roc_utils_can_pair <- function(roc1, roc2, return.paired.rocs, reuse.auc, reuse.ci, reuse.smooth, given.only) {
  # check return.paired.rocs
  if (!is.logical(return.paired.rocs) || length(return.paired.rocs) != 1) {
    stop("'return.paired.rocs' must be either TRUE or FALSE.")
  }
  # An auc given as input is the AUC of its paired curve (reuse.auc), as in
  # ci.auc.auc: re-computed only if the curve is not the one it holds.
  auc1 <- roc1
  auc2 <- roc2
  take.auc <- function(roc, auc) {
    if (inherits(auc, "auc") && reuse.auc && !is.null(roc)) {
      roc$auc <- if (identical(roc, attr(auc, "roc"))) auc else roc_utils_reuse_auc(roc, auc)
    }
    roc
  }
  # Recover base ROC curves (not auc, aupr, auprg or smoothed)
  if (inherits(roc1, c("auc", "aupr", "auprg"))) {
    roc1 <- roc_utils_curve_of_area(roc1)
  }
  if (inherits(roc2, c("auc", "aupr", "auprg"))) {
    roc2 <- roc_utils_curve_of_area(roc2)
  }
  oroc1 <- oroc2 <- NULL # the original smoothed curves, if any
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
      args[vapply(args, inherits, logical(1), c("auc", "aupr", "auprg"))] <- NULL
      args$roc <- args$names <- args$class <- NULL
      roc$ci <- do.call(class(source$ci)[1], c(list(roc), args))
    }
    roc
  }
  if ("smooth.roc" %in% class(roc1)) {
    oroc1 <- roc1
    roc1 <- attr(roc1, "roc")
  }
  if ("smooth.roc" %in% class(roc2)) {
    oroc2 <- roc2
    roc2 <- attr(roc2, "roc")
  }
  if (given.only && (isFALSE(roc1$response.given) || isFALSE(roc2$response.given))) {
    return(FALSE)
  }
  # Check if the levels are the same. Otherwise it is not paired.
  # Compare them as character: levels given explicitly are stored as given
  # (numeric, factor...) while the default levels are character
  if (!identical(as.character(roc1$levels), as.character(roc2$levels))) {
    return(FALSE)
  }
  # check if responses of roc 1 and 2 are identical. Ignore the names (a
  # formula gives the row names, as model.response() does), but not the
  # na.action attribute: two curves that lost different observations must be
  # paired on the observations they share, below.
  different.weights <- !identical(as.numeric(roc1$original.weights), as.numeric(roc2$original.weights))
  if (roc_utils_same_observations(roc1, roc2)) {
    if (different.weights) {
      return(structure(FALSE, different.weights = TRUE))
    }
    retval <- TRUE
    if (return.paired.rocs) {
      # Return the smoothed curves if the input was smoothed
      attr(retval, "roc1") <- take.auc(if (is.null(oroc1)) roc1 else if (reuse.smooth) oroc1 else with.ci(with.auc(roc1, oroc1), oroc1), auc1)
      attr(retval, "roc2") <- take.auc(if (is.null(oroc2)) roc2 else if (reuse.smooth) oroc2 else with.ci(with.auc(roc2, oroc2), oroc2), auc2)
    }
    return(retval)
  } else {
    # Make sure the difference is not only due to missing values
    # compare original response (with NAs and response not in levels)
    if (identical(unname(roc1$original.response), unname(roc2$original.response))) {
      if (different.weights) {
        return(structure(FALSE, different.weights = TRUE))
      }
      retval <- TRUE
      if (!return.paired.rocs) {
        return(retval)
      }
      # else prepare paired ROCs
      idx.exclude <- is.na(roc1$original.predictor) | is.na(roc2$original.predictor) | is.na(roc1$original.response) | !roc1$original.response %in% roc1$levels
      # (a missing or null observation weight leaves the observation out of both curves)
      idx.exclude[is.na(roc1$original.weights) | roc1$original.weights == 0] <- TRUE
      roc1.paired <- roc(roc1$original.response[!idx.exclude], roc1$original.predictor[!idx.exclude], levels = roc1$levels, percent = roc1$percent, na.rm = FALSE, direction = roc1$direction, weights = roc1$original.weights[!idx.exclude])
      roc2.paired <- roc(roc2$original.response[!idx.exclude], roc2$original.predictor[!idx.exclude], levels = roc2$levels, percent = roc2$percent, na.rm = FALSE, direction = roc2$direction, weights = roc2$original.weights[!idx.exclude])
      # Print the data as the input curves, not as the expressions above
      for (field in c("call", "predictor.name", "response.name", "response.given")) {
        roc1.paired[[field]] <- roc1[[field]]
        roc2.paired[[field]] <- roc2[[field]]
      }
      # Re-use auc/ci/smooth for roc1: those of the input curve
      source.roc1 <- if (is.null(oroc1)) roc1 else oroc1
      if (!is.null(oroc1) && reuse.smooth) {
        roc1.paired <- roc_utils_resmooth_as(roc1.paired, oroc1)
      }
      roc1.paired <- with.ci(with.auc(roc1.paired, source.roc1), source.roc1)
      # Re-use auc/ci/smooth for roc2: those of the input curve
      source.roc2 <- if (is.null(oroc2)) roc2 else oroc2
      if (!is.null(oroc2) && reuse.smooth) {
        roc2.paired <- roc_utils_resmooth_as(roc2.paired, oroc2)
      }
      roc2.paired <- with.ci(with.auc(roc2.paired, source.roc2), source.roc2)

      # Attach ROCs and return value
      attr(retval, "roc1") <- take.auc(roc1.paired, auc1)
      attr(retval, "roc2") <- take.auc(roc2.paired, auc2)
      return(retval)
    } else {
      return(FALSE)
    }
  }
}

# The AUC of 'roc' with the specification of 'auc'
roc_utils_reuse_auc <- function(roc, auc) {
  args <- attributes(auc)
  args$roc <- roc
  do.call("auc.roc", args)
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

roc_utils_paired_different_weights <- "'paired = TRUE' cannot be applied to ROC curves with different observation weights."

roc_utils_not_paired_automatically <- paste(
  "ROC curves built from 'controls' and 'cases' are not paired automatically.",
  "Use 'paired = TRUE' if they hold the same patients in the same order, or 'paired = FALSE' if they do not."
)

# The pairing decision of roc.test, cov and power.roc.test:
# - paired = TRUE requires curves that can be paired (roc_utils_can_pair);
# - paired = FALSE treats the curves as unpaired;
# - paired = NULL detects it with are.paired() and tells the decision, with a
#   warning for the curves that can be paired but have no given response.
# Returns TRUE with the re-paired curves in attributes "roc1" and "roc2", or
# FALSE.
roc_utils_paired <- function(roc1, roc2, paired) {
  paired <- roc_utils_check_paired(paired)
  if (!is.null(paired) && !paired) {
    return(FALSE)
  }
  can.pair <- roc_utils_can_pair(roc1, roc2,
    return.paired.rocs = TRUE, reuse.auc = TRUE, reuse.ci = FALSE, reuse.smooth = TRUE,
    given.only = FALSE
  )
  if (!is.null(paired)) {
    if (isTRUE(attr(can.pair, "different.weights"))) {
      stop(simpleError(roc_utils_paired_different_weights, sys.call(-1)))
    }
    if (!can.pair) {
      stop(simpleError("'paired = TRUE' cannot be applied to unpaired ROC curves.", sys.call(-1)))
    }
    return(can.pair)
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
  can.pair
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
  every.pair <- function(given.only) {
    unlist(lapply(seq_along(rocs)[-1], function(j) {
      vapply(seq_len(j - 1), function(i) {
        can.pair <- roc_utils_can_pair(rocs[[i]], rocs[[j]],
          return.paired.rocs = FALSE, reuse.auc = TRUE, reuse.ci = FALSE, reuse.smooth = TRUE,
          given.only = given.only
        )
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
