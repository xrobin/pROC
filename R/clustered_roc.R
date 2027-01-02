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

# The ROC curve of several observations per patient (or any other cluster),
# which are not independent: the points and the AUC are those of roc(), but
# not the variance. The curve is a 'roc' (roc.default) with the cluster of
# each observation, but without the class: a function that does not know of the
# clusters must not take it for a curve of independent observations.
clustered_roc <- function(...) {
  UseMethod("clustered_roc")
}

clustered_roc.formula <- function(formula, data, ..., cluster, subset, na.action) {
  data.missing <- missing(data)
  roc.data <- roc_utils_extract_formula(formula, data, ...,
    data.missing = data.missing,
    call = match.call(), extract.cluster = TRUE
  )
  names <- roc.data$predictor.names
  if (length(names) == 0) {
    stop("Invalid formula: at least 1 predictor is required in a formula of type response~predictor.")
  }
  matched.call <- match.call()
  curves <- lapply(seq_along(names), function(i) {
    roc <- clustered_roc.default(roc.data$response, roc.data$predictors[[i]], roc.data$cluster, ...)
    if (!roc_utils_is_curve(roc)) {
      return(roc) # NA or NaN: nothing to decorate
    }
    if (length(names) > 1) {
      # The call of a single curve
      formula[[length(formula)]] <- str2lang(roc.data$predictor.terms[i])
      matched.call$formula <- formula
    }
    roc_utils_set_call_names(roc, matched.call, names[i], roc.data$response.name)
  })
  if (length(names) == 1) {
    return(curves[[1]])
  }
  names(curves) <- names
  curves
}

clustered_roc.default <- function(response, predictor, cluster,
                                  levels,
                                  percent = FALSE,
                                  na.rm = TRUE,
                                  direction = c("auto", "<", ">"),
                                  quiet = FALSE,
                                  ...) {
  if (...length() > 0) {
    # (match.call: not evaluated)
    dots <- names(match.call(expand.dots = FALSE)$...)
    dots <- if (is.null(dots)) "(unnamed)" else ifelse(dots == "", "(unnamed)", sprintf("'%s'", dots))
    stop(sprintf("Unused argument of 'clustered_roc': %s.", paste(dots, collapse = ", ")))
  }
  if (!is.atomic(cluster) || !is.null(dim(cluster)) || length(cluster) != NROW(response)) {
    stop("'cluster' must be a vector or factor of the same length as 'response'.")
  }
  # An observation without a cluster is missing, as one without a predictor.
  # (roc.default checks the length of the predictor)
  if (length(predictor) == length(cluster)) {
    predictor[is.na(cluster)] <- NA
  }
  roc <- if (missing(levels)) {
    roc.default(response, predictor, percent = percent, na.rm = na.rm, direction = direction, quiet = quiet, auc = FALSE)
  } else {
    roc.default(response, predictor, levels = levels, percent = percent, na.rm = na.rm, direction = direction, quiet = quiet, auc = FALSE)
  }
  if (!roc_utils_is_curve(roc)) {
    return(roc) # NA or NaN
  }
  roc$call <- match.call()
  # the clusters of the observations of roc$predictor and roc$response
  roc$cluster <- cluster[sort(unlist(roc_utils_observation_rows(roc)))]
  roc$original.cluster <- cluster
  class(roc) <- c("clustered.roc", "basic.roc")
  roc$auc <- auc(roc)
  roc
}

# The clusters of the observations of a curve, as numbers: of its controls and
# of its cases, in the order of roc$controls and roc$cases, and how many there
# are
roc_utils_cluster_ids <- function(roc) {
  id <- match(roc$cluster, unique(roc$cluster))
  list(
    controls = id[roc$response %in% roc$levels[1]],
    cases = id[roc$response %in% roc$levels[2]],
    n = max(id)
  )
}

##########  What is not available for clustered curves  ##########

# What assumes independent observations
roc_utils_stop_if_clustered <- function(roc, what) {
  if (!is.null(roc$cluster)) {
    stop(sprintf("%s is not supported for clustered ROC curves.", what), call. = FALSE)
  }
}

not_available_for_clusters <- function(what) {
  force(what)
  function(...) {
    stop(sprintf("'%s' is not supported for clustered ROC curves.", what), call. = FALSE)
  }
}

var.clustered.roc <- var.clustered.auc <- not_available_for_clusters("var")
cov.clustered.roc <- cov.clustered.auc <- not_available_for_clusters("cov")
roc.test.clustered.roc <- roc.test.clustered.auc <- not_available_for_clusters("roc.test")
are.paired.clustered.roc <- are.paired.clustered.auc <- not_available_for_clusters("are.paired")
confint.clustered.roc <- confint.clustered.auc <- not_available_for_clusters("confint")
smooth.clustered.roc <- not_available_for_clusters("smooth")
power.roc.test.clustered.roc <- power.roc.test.clustered.auc <- not_available_for_clusters("power.roc.test")
