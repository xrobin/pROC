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

# Whether 'x' (any object) is a clustered curve, smoothed or not, or an area
# of one
roc_utils_is_clustered <- function(x) {
  inherits(x, c("clustered.roc", "clustered.smooth.roc", "clustered.auc")) ||
    (inherits(x, c("aupr", "auprg")) && roc_utils_is_clustered(attr(x, "roc")))
}

# The clusters of the curves 'rocs' ($cluster, or another field) in a form that
# can be compared: as numbers if they all are, by their labels if none is, and
# by the labels of their numbers otherwise ("100000" and "1e+05" are labels of
# the same number), except the distinct labels of a curve that are the same
# number ("5" and "05"), which are kept
roc_utils_comparable_clusters <- function(rocs, field = "cluster") {
  clusters <- lapply(rocs, `[[`, field)
  is.number <- vapply(clusters, is.numeric, logical(1))
  if (all(is.number)) {
    return(lapply(clusters, as.numeric))
  } else if (!any(is.number)) {
    return(lapply(clusters, as.character))
  }
  # (17 digits tell any two numbers apart)
  number.label <- function(x) {
    x <- as.numeric(x) + 0 # without names, and -0 is 0
    ifelse(is.na(x), NA_character_, sprintf("%.17g", x))
  }
  lapply(clusters, function(cluster) {
    if (is.numeric(cluster)) {
      return(number.label(cluster))
    }
    cluster <- as.character(cluster)
    labels <- unique(cluster)
    new.labels <- vapply(labels, function(label) {
      value <- utils::type.convert(label, na.strings = character(0), as.is = TRUE)
      if (is.numeric(value)) number.label(value) else label
    }, character(1), USE.NAMES = FALSE)
    same <- new.labels %in% new.labels[duplicated(new.labels)]
    new.labels[same] <- labels[same]
    new.labels[match(cluster, labels)]
  })
}

##########  Cluster bootstrap  ##########

# The bootstrap draws clusters with all their observations (Rutter, 2000).
# What it draws from: the positions of the controls and of the cases of each
# cluster, and whether it has any case (with.cases), from the clusters of the
# controls and of the cases (roc_utils_cluster_ids())
roc_utils_resampling_clusters <- function(ids) {
  positions <- function(id) unname(split(seq_along(id), factor(id, seq_len(ids$n))))
  clusters <- list(controls = positions(ids$controls), cases = positions(ids$cases))
  clusters$with.cases <- lengths(clusters$cases) > 0
  clusters
}

# A curve with them, prepared once for all the replicates. Curves without
# clusters are returned as they are.
roc_utils_with_resampling_clusters <- function(roc) {
  if (!is.null(roc$cluster) && is.null(roc$resampling.clusters)) {
    roc$resampling.clusters <- roc_utils_resampling_clusters(roc_utils_cluster_ids(roc))
  }
  roc
}

# The same for paired curves: the positions are the rows of pairing$controls
# and pairing$cases (roc_utils_pair()), observations that some curves can lack
roc_utils_pairing_clusters <- function(rocs, pairing) {
  clusters <- roc_utils_comparable_clusters(rocs)
  all.clusters <- unique(unlist(clusters))
  ids.of <- function(class, level) {
    ids <- rep(NA_integer_, nrow(pairing[[class]]))
    for (k in seq_along(rocs)) {
      in.class <- rocs[[k]]$response %in% rocs[[k]]$levels[level]
      of.curve <- match(clusters[[k]], all.clusters)[in.class][pairing[[class]][, k]]
      ids <- ifelse(is.na(ids), of.curve, ids)
    }
    ids
  }
  roc_utils_resampling_clusters(list(controls = ids.of("controls", 1), cases = ids.of("cases", 2), n = length(all.clusters)))
}

# The positions of the controls and of the cases of one resample of
# 'clusters'. Stratified: the clusters with any case and those without are
# drawn separately, each as many times as there are (Rutter, 2000, p. 415).
# The numbers of controls and cases vary in both cases.
roc_utils_draw_clusters <- function(clusters, stratified) {
  draw <- function(x) x[sample.int(length(x), replace = TRUE)]
  drawn <- if (stratified) {
    c(draw(which(clusters$with.cases)), draw(which(!clusters$with.cases)))
  } else {
    draw(seq_along(clusters$with.cases))
  }
  list(
    controls = unlist(clusters$controls[drawn], use.names = FALSE),
    cases = unlist(clusters$cases[drawn], use.names = FALSE)
  )
}

##########  What is not available for clustered curves  ##########

# What assumes independent observations
roc_utils_stop_if_clustered <- function(roc, what) {
  if (roc_utils_is_clustered(roc)) {
    stop(sprintf("%s is not supported for clustered ROC curves.", what), call. = FALSE)
  }
}

not_available_for_clusters <- function(what) {
  force(what)
  function(...) {
    stop(sprintf("'%s' is not supported for clustered ROC curves.", what), call. = FALSE)
  }
}

power.roc.test.clustered.roc <- power.roc.test.clustered.smooth.roc <- power.roc.test.clustered.auc <- not_available_for_clusters("power.roc.test")
