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

##########  AUC of two ROC curves (roc.test, cov)  ##########

# pairing: the positions of the observations of each patient in the paired
# curves (roc_utils_pair)
bootstrap.cov <- function(roc1, roc2, pairing, boot.n, boot.stratified, boot.return, smoothing.args,
                          progress = FALSE, cl = NULL, test = "boot") {
  # One column per replicate, holding the statistic of each curve.
  resampled.values <- bootstrap.replicates(boot.n, bootstrap.test.replicate,
    roc1 = roc_utils_sort_for_resampling(roc1, boot.stratified),
    roc2 = roc_utils_sort_for_resampling(roc2, boot.stratified),
    stratified = boot.stratified, test = test,
    x = NULL, pairing = roc_utils_pairing_for_resampling(list(roc1, roc2), pairing, boot.stratified),
    smoothing.args = smoothing.args,
    FUN.VALUE = c(NA_real_, NA_real_), progress = progress, cl = cl
  )
  resampled.values <- roc_utils_drop_na_replicates(resampled.values, margin = 2L)

  cov <- stats::cov(resampled.values[1, ], resampled.values[2, ])
  if (boot.return) {
    attr(cov, "resampled.values") <- resampled.values
  }
  return(cov)
}

# AUCs of a list of curves in each replicate (roc.test.list, cov.list): one
# row per curve and one column per replicate. With 'type' ("aupr" or
# "auprg"), their areas under the PR or PRG curve.
# pairing: for paired curves, the positions of the observations of each
# patient in them (roc_utils_pair); NULL for unpaired curves
bootstrap.list <- function(rocs, smoothing.args, pairing, boot.n, boot.stratified, progress = FALSE, cl = NULL,
                           type = NULL) {
  resampled.values <- bootstrap.replicates(boot.n, bootstrap.list.replicate,
    rocs = lapply(rocs, roc_utils_sort_for_resampling, boot.stratified),
    smoothing.args = smoothing.args,
    pairing = if (!is.null(pairing)) roc_utils_pairing_for_resampling(rocs, pairing, boot.stratified),
    stratified = boot.stratified, type = type,
    FUN.VALUE = rep(NA_real_, length(rocs)), progress = progress, cl = cl
  )
  roc_utils_drop_na_replicates(resampled.values, margin = 2L)
}

# pairing: for paired curves, the positions of the observations of each
# patient in them (roc_utils_pair); NULL for unpaired curves
bootstrap.test <- function(roc1, roc2, test, x, pairing, boot.n, boot.stratified, smoothing.args,
                           progress = FALSE, cl = NULL) {
  # One column per replicate, holding the statistic of each curve.
  resampled.values <- bootstrap.replicates(boot.n, bootstrap.test.replicate,
    roc1 = roc_utils_sort_for_resampling(roc1, boot.stratified),
    roc2 = roc_utils_sort_for_resampling(roc2, boot.stratified),
    stratified = boot.stratified, test = test,
    x = x, pairing = if (!is.null(pairing)) roc_utils_pairing_for_resampling(list(roc1, roc2), pairing, boot.stratified),
    smoothing.args = smoothing.args,
    FUN.VALUE = c(NA_real_, NA_real_), progress = progress, cl = cl
  )

  diffs <- roc_utils_drop_na_replicates(
    resampled.values[1, ] - resampled.values[2, ]
  )

  if (!is.null(smoothing.args$roc1)) {
    roc1 <- roc_utils_resmooth(roc1, smoothing.args$roc1, reuse.auc = TRUE)
  }
  if (!is.null(smoothing.args$roc2)) {
    roc2 <- roc_utils_resmooth(roc2, smoothing.args$roc2, reuse.auc = TRUE)
  }

  if (test == "sp") {
    coord1 <- coords(roc1, x = x, input = c("specificity"), ret = c("sensitivity"))[1, 1]
    coord2 <- coords(roc2, x = x, input = c("specificity"), ret = c("sensitivity"))[1, 1]
  } else if (test == "se") {
    coord1 <- coords(roc1, x = x, input = c("sensitivity"), ret = c("specificity"))[1, 1]
    coord2 <- coords(roc2, x = x, input = c("sensitivity"), ret = c("specificity"))[1, 1]
  } else if (test %in% c("aupr", "auprg")) {
    coord1 <- bootstrap.pr.statistic(roc1, test)
    coord2 <- bootstrap.pr.statistic(roc2, test)
  } else {
    coord1 <- as.numeric(roc1$auc)
    coord2 <- as.numeric(roc2$auc)
  }
  # the tested values, reported as estimates by roc.test, and the difference
  # with its bootstrap standard error, for the statistic and the confidence
  # interval
  return(list(estimate = c(coord1, coord2), d = coord1 - coord2, sig = sd(diffs)))
}

##########  Running the replicates  ##########

# The one place bootstrap replicates are iterated.
#
# Calls FUN(i, ...) for i in 1:boot.n and assembles the results. Every
# bootstrap in pROC goes through here, so what applies to all of them --
# progress reporting and parallel execution -- has a single home instead of
# being repeated at two dozen call sites.
#
# FUN.VALUE is the NA replicate of the caller: a vector, or a matrix (a
# replicate that is a data frame of numeric columns, such as those of the
# coordinates, is
# taken column by column, as a matrix; unlist() is much faster than
# as.matrix()).
# Every replicate must have its length and type: vapply() makes a wrong shape
# an error instead of values shifted or recycled between replicates. The
# replicates are assembled as vapply() does, one column (or one slice of the
# array) per replicate, or with simplify = "rows" one row per replicate
# (the sensitivities or specificities of ci_rates()).
bootstrap.replicates <- function(boot.n, FUN, ..., FUN.VALUE,
                                 simplify = c("columns", "rows"),
                                 progress = FALSE, cl = NULL) {
  boot.n <- roc_utils_check_boot_n(boot.n)
  simplify <- match.arg(simplify)
  force(FUN)
  cluster <- roc_utils_resolve_cluster(cl)
  if (!is.null(cluster$cluster)) {
    if (cluster$owned) {
      on.exit(stopCluster(cluster$cluster))
    }
    if (isTRUE(progress)) {
      message(sprintf(
        "Bootstrapping %i replicates on %i workers...",
        boot.n, length(cluster$cluster)
      ))
    }
    replicates <- bootstrap.replicates.parallel(cluster$cluster, boot.n, FUN, ...)
  } else if (isTRUE(progress)) {
    replicates <- bootstrap.replicates.with.progress(boot.n, FUN, ...)
  } else {
    replicates <- lapply(seq_len(boot.n), FUN, ...)
  }
  values <- vapply(replicates, function(value) {
    if (is.data.frame(value)) unlist(value, use.names = FALSE) else value
  }, FUN.VALUE)
  if (simplify == "rows") {
    t(matrix(values, nrow = length(FUN.VALUE)))
  } else {
    values
  }
}

# boot.n is a replicate count, read as seq_len() does: a fraction is
# truncated, a vector uses its first element with a warning, and boot.n = 0
# runs no replicate. Values that seq_len() rejects (NA, negative, infinite or
# not a number) stop with a clear error. Values that seq_len() coerces (such
# as "10") are accepted. Returns the number of replicates.
roc_utils_check_boot_n <- function(boot.n) {
  n <- if (length(boot.n) >= 1 && is.atomic(boot.n)) as.numeric(boot.n[1]) else NA
  if (!is.finite(n) || n < 0) {
    stop("'boot.n' must be a non-negative number.")
  }
  if (length(boot.n) > 1) {
    warning("first element used of 'boot.n' argument")
  }
  trunc(n)
}

# The bar is updated about a hundred times rather than once per replicate: a
# setTxtProgressBar() call costs around 6 microseconds against the 0.7-5
# milliseconds a replicate takes, which is a percent or so of the total if it
# is called every time, and nothing at all when throttled.
bootstrap.replicates.with.progress <- function(boot.n, FUN, ...) {
  every <- max(1L, boot.n %/% 100L)
  pb <- utils::txtProgressBar(min = 0, max = boot.n, style = 3)
  on.exit({
    utils::setTxtProgressBar(pb, boot.n)
    close(pb)
  })
  replicates <- vector("list", boot.n)
  for (i in seq_len(boot.n)) {
    replicates[[i]] <- FUN(i, ...)
    if (i %% every == 0L) {
      utils::setTxtProgressBar(pb, i)
    }
  }
  replicates
}

# Run the replicates on a cluster.
#
# Each replicate gets its own L'Ecuyer-CMRG stream, so which worker happens to
# run it, and how many workers there are, make no difference to the result.
# The worker closure is built in an empty environment and given only what it
# needs: a closure defined here would otherwise drag this frame -- including
# the cluster object itself -- to every worker.
bootstrap.replicates.parallel <- function(cluster, boot.n, FUN, ...) {
  force(FUN)
  streams <- roc_utils_rng_streams(boot.n)
  # The extra arguments ride in the worker's environment rather than through
  # parLapply's '...': parLapply forwards those into clusterApply(x = , fun = )
  # and ci_coords_curve() passes an argument called 'x', which would collide.
  #
  # quote = TRUE matters. The smoothing.args of a smoothed curve can hold
  # unevaluated expressions (such as a plotmath title), and do.call() would
  # otherwise evaluate them here instead of passing them on.
  #
  # The worker is made by a factory whose enclosure is the global environment,
  # so its own environment holds the factory's three arguments and nothing
  # else. They are forced so that no promise pointing back here is shipped.
  make.worker <- function(fun, fun.args, rng.streams) {
    force(fun)
    force(fun.args)
    force(rng.streams)
    function(i) {
      # The cluster may be the user's, its generator seeded for their own work
      # (clusterSetRNGStream()): leave it as it was, as on the master.
      had.seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
      if (had.seed) {
        worker.seed <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
      }
      worker.kind <- RNGkind()
      on.exit({
        # Set only the kinds the replicate changed: setting an unchanged
        # sample.kind = "Rounding" again would repeat its warning
        kinds <- list(kind = worker.kind[1], normal.kind = worker.kind[2], sample.kind = worker.kind[3])
        changed <- RNGkind() != worker.kind
        if (any(changed)) {
          do.call(RNGkind, kinds[changed])
        }
        if (had.seed) {
          assign(".Random.seed", worker.seed, envir = globalenv())
        } else {
          rm(".Random.seed", envir = globalenv())
        }
      })
      assign(".Random.seed", rng.streams[[i]], envir = globalenv())
      do.call(fun, c(list(i), fun.args), quote = TRUE)
    }
  }
  environment(make.worker) <- globalenv()
  worker <- make.worker(FUN, list(...), streams)
  parLapply(cluster, seq_len(boot.n), worker)
}

# One independent random number stream per replicate.
#
# L'Ecuyer-CMRG lets a single seed be split into sub-sequences far enough apart
# that they never overlap. Giving one to each replicate -- rather than one to
# each worker, as parallel::clusterSetRNGStream does -- means a replicate's
# numbers depend only on the seed and its index, so the same seed gives the
# same answer whatever the number of workers.
#
# The seed is drawn from the caller's own stream, so set.seed() still governs
# the result; the caller's generator is then restored exactly as it was.
# Restoring .Random.seed is enough: its first element encodes the three
# RNGkind() kinds, which R switches back to the next time it reads the seed
# (any draw, or RNGkind()). Unlike setting RNGkind() again, this does not
# repeat the warning about the "Rounding" sampler.
roc_utils_rng_streams <- function(boot.n) {
  if (!exists(".Random.seed", envir = globalenv())) {
    set.seed(NULL)
  }
  seed <- sample.int(.Machine$integer.max, 1L)
  caller.seed <- get(".Random.seed", envir = globalenv())
  on.exit(assign(".Random.seed", caller.seed, envir = globalenv()))
  set.seed(seed, kind = "L'Ecuyer-CMRG")
  streams <- vector("list", boot.n)
  stream <- get(".Random.seed", envir = globalenv())
  for (i in seq_len(boot.n)) {
    streams[[i]] <- stream
    stream <- nextRNGStream(stream)
  }
  streams
}

# What to run the bootstrap on.
#
# Returns the cluster and whether pROC created it, since a cluster pROC made
# must also be stopped by pROC. See ?ci for the accepted values.
roc_utils_resolve_cluster <- function(cl) {
  none <- list(cluster = NULL, owned = FALSE)
  if (is.null(cl) || isFALSE(cl)) {
    return(none)
  }
  if (isTRUE(cl)) {
    cluster <- getDefaultCluster()
    if (is.null(cluster)) {
      stop("'cl = TRUE' needs a default cluster: register one with parallel::setDefaultCluster(), pass a cluster object, or give the number of workers.")
    }
    return(list(cluster = cluster, owned = FALSE))
  }
  # Covers PSOCK, FORK, MPI and mirai clusters alike: they all extend
  # "cluster", so parLapply() works on any of them.
  if (inherits(cl, "cluster")) {
    return(list(cluster = cl, owned = FALSE))
  }
  if (is.numeric(cl) && length(cl) == 1L && !is.na(cl) && cl >= 1) {
    # Forking is nearly free to start, so creating the cluster for the
    # duration of one call costs little; Windows has no fork and pays the
    # socket cluster's startup instead.
    cluster <- if (.Platform$OS.type == "unix") {
      makeForkCluster(as.integer(cl))
    } else {
      makePSOCKcluster(as.integer(cl))
    }
    return(list(cluster = cluster, owned = TRUE))
  }
  stop("'cl' must be NULL or FALSE for a sequential bootstrap, a cluster from parallel::makeCluster(), TRUE to use parallel::getDefaultCluster(), or the number of workers.")
}

# Which progress bar, if any, the user asked for.
#
# TRUE/FALSE is the supported form. The pre-1.19 plyr-backed API took the name
# of a plyr progress bar ("none", "text", "win", "tk"), or the list stored in
# the pROCProgress option; those spellings are still understood so that old
# scripts and .Rprofile settings keep working, but only a text bar is drawn.
roc_utils_normalise_progress <- function(progress) {
  if (is.null(progress)) {
    return(FALSE)
  }
  if (is.list(progress)) {
    progress <- progress$name
  }
  if (is.character(progress)) {
    return(!identical(progress, "none"))
  }
  isTRUE(progress)
}

##########  Resampling  ##########

# The indices of one bootstrap resample of a ROC curve's observations.
#
# A stratified resample draws controls and cases separately, so each class
# keeps its original size; a non-stratified resample draws observations, so
# the class sizes vary between replicates. See the "stratified bootstrap"
# discussion in ?ci for which to prefer. Paired curves share these indices.
# Of a clustered curve, the clusters are drawn (roc_utils_draw_clusters()).
roc_utils_resample_idx <- function(roc, stratified) {
  if (!is.null(roc$cluster)) {
    return(roc_utils_draw_clusters(roc_utils_with_resampling_clusters(roc)$resampling.clusters, stratified))
  }
  if (stratified) {
    list(
      controls = sample.int(length(roc$controls), replace = TRUE),
      cases = sample.int(length(roc$cases), replace = TRUE)
    )
  } else {
    list(observations = sample.int(length(roc$predictor), replace = TRUE))
  }
}

# The indices of one resample of the patients of paired curves (the rows of
# 'pairing', roc_utils_pairing_for_resampling), for each curve as
# roc_utils_resample_idx() gives them: those of the patients it holds.
# Curves that hold the same patients get the indices of
# roc_utils_resample_idx(). Of clustered curves, the clusters are drawn.
roc_utils_resample_paired_idx <- function(pairing, stratified) {
  held <- function(positions, rows, k) {
    idx <- positions[rows, k]
    idx[!is.na(idx)]
  }
  if (!is.null(pairing$clusters)) {
    rows <- roc_utils_draw_clusters(pairing$clusters, stratified)
    return(lapply(seq_len(ncol(pairing$cases)), function(k) {
      list(controls = held(pairing$controls, rows$controls, k), cases = held(pairing$cases, rows$cases, k))
    }))
  }
  if (pairing$complete) {
    # every patient in every curve, at the same position in each
    idx <- if (stratified) {
      list(
        controls = sample.int(nrow(pairing$controls), replace = TRUE),
        cases = sample.int(nrow(pairing$cases), replace = TRUE)
      )
    } else {
      list(observations = sample.int(nrow(pairing$controls) + nrow(pairing$cases), replace = TRUE))
    }
    return(rep(list(idx), ncol(pairing$cases)))
  }
  if (stratified) {
    controls <- sample.int(nrow(pairing$controls), replace = TRUE)
    cases <- sample.int(nrow(pairing$cases), replace = TRUE)
    lapply(seq_len(ncol(pairing$cases)), function(k) {
      list(controls = held(pairing$controls, controls, k), cases = held(pairing$cases, cases, k))
    })
  } else {
    observations <- sample.int(nrow(pairing$observations), replace = TRUE)
    lapply(seq_len(ncol(pairing$observations)), function(k) {
      list(observations = held(pairing$observations, observations, k))
    })
  }
}

# 'pairing' (roc_utils_pair) of the curves 'rocs' with, for a resample that is
# not stratified (and some patients missing from some curves), 'observations': the positions of the observations of each
# patient in the predictor of each curve, in the order of the predictor of
# the first curve
# 'complete': every patient in every curve, at the same position in each.
# 'clusters': for clustered curves, the clusters of the rows of 'pairing'.
roc_utils_pairing_for_resampling <- function(rocs, pairing, stratified) {
  if (!is.null(rocs[[1]]$cluster)) {
    pairing$clusters <- roc_utils_pairing_clusters(rocs, pairing)
    return(pairing)
  }
  pairing$complete <- !anyNA(unlist(pairing))
  if (stratified || pairing$complete) {
    return(pairing)
  }
  positions <- vapply(seq_along(rocs), function(k) {
    in.predictor <- function(class, positions) which(rocs[[k]]$response %in% rocs[[k]]$levels[class])[positions]
    c(in.predictor(1, pairing$controls[, k]), in.predictor(2, pairing$cases[, k]))
  }, integer(nrow(pairing$controls) + nrow(pairing$cases)))
  positions <- matrix(positions, ncol = length(rocs))
  pairing$observations <- positions[order(positions[, 1]), , drop = FALSE]
  pairing
}

# One bootstrap resample of a ROC curve's observations.
roc_utils_resample <- function(roc, stratified, idx = roc_utils_resample_idx(roc, stratified)) {
  if (is.null(idx$observations)) {
    controls <- roc$controls[idx$controls]
    cases <- roc$cases[idx$cases]
    predictor <- roc_utils_combine_predictor(controls, cases)
    response <- c(
      rep(roc$levels[1], length(controls)),
      rep(roc$levels[2], length(cases))
    )
    # An observation is resampled with its weight
    weights <- roc_utils_class_weights(roc)
    weights <- c(weights$controls[idx$controls], weights$cases[idx$cases])
  } else {
    predictor <- roc$predictor[idx$observations]
    response <- roc$response[idx$observations]
    weights <- roc$weights[idx$observations]
    # Subset rather than split(): a class missing from the resample must give
    # an empty vector of the predictor's type (split() gives NULL), so that
    # ordered predictors can still be combined and the replicate dropped
    controls <- predictor[response %in% roc$levels[1]]
    cases <- predictor[response %in% roc$levels[2]]
  }
  list(
    controls = controls, cases = cases, predictor = predictor, response = response,
    weights = weights, levels = roc$levels
  )
}

# Prepares a curve for its bootstrap replicates: sorting the predictor is
# most of the cost of a curve, and the values of a resample are those of the
# curve, so the callers of bootstrap.replicates() sort them once, here, and
# each replicate only counts the observations it drew at each value
# (roc_utils_resampled_points()). Adds to a curve with a numeric predictor
# and without observation weights:
# sorted$values: the distinct values of the predictor, in the order of
#   roc_utils_curve_points();
# sorted$controls, sorted$cases: for stratified resamples, the position in
#   'values' of each control and case;
# sorted$observations: for non-stratified resamples, the position of each
#   observation, negative for the controls and NA for an observation that
#   roc_utils_resample() puts in neither class.
# Any other curve is returned as it is: its replicates build their curves
# from the resampled observations.
# A clustered curve is also given its 'resampling.clusters'. Its resamples are
# controls and cases, as stratified ones.
roc_utils_sort_for_resampling <- function(roc, stratified) {
  roc <- roc_utils_with_resampling_clusters(roc)
  stratified <- stratified || !is.null(roc$cluster)
  if (roc_utils_is_ordered_roc(roc) || !is.null(roc$weights)) {
    return(roc)
  }
  # What roc_utils_resample() draws from. The vectors below are as long as
  # the predictor: each is released as soon as it is not needed
  predictor <- if (stratified) {
    roc_utils_combine_predictor(roc$controls, roc$cases)
  } else {
    roc_utils_combine_predictor(roc$predictor)
  }
  predictor.order <- order(predictor, decreasing = roc$direction == "<")
  predictor <- predictor[predictor.order]
  first <- !duplicated(predictor)
  values <- predictor[first]
  predictor <- NULL
  position <- integer(length(first))
  position[predictor.order] <- cumsum(first)
  predictor.order <- first <- NULL
  if (stratified) {
    n.controls <- length(roc$controls)
    roc$sorted <- list(
      values = values,
      controls = position[seq_len(n.controls)],
      cases = position[n.controls + seq_along(roc$cases)]
    )
  } else {
    side <- c(-1L, 1L)[match(roc$response, roc$levels[1:2])]
    roc$sorted <- list(values = values, observations = position * side)
  }
  roc
}

# The thresholds, sensitivities (se) and specificities (sp) of the resample
# 'idx' (roc_utils_resample_idx()) of a curve, as roc_utils_curve_points()
# gives them for the resampled controls and cases, or NULL for a resample
# without controls or without cases. 'sorted', 'direction' and 'scale' are
# those of the curve (roc_utils_sort_for_resampling()).
roc_utils_resampled_points <- function(sorted, idx, direction, scale) {
  n.values <- length(sorted$values)
  # The number of controls and cases drawn at each value: tabulate() counts
  # the positive positions only, and no NA. As in roc_utils_curve_points(),
  # each vector as long as the predictor is released as soon as it is not
  # needed.
  if (is.null(idx$observations)) {
    fp <- tabulate(sorted$controls[idx$controls], n.values)
    tp <- tabulate(sorted$cases[idx$cases], n.values)
  } else {
    observations <- sorted$observations[idx$observations]
    tp <- tabulate(observations, n.values)
    fp <- tabulate(-observations, n.values)
    observations <- NULL
  }
  ncontrols <- sum(fp)
  ncases <- sum(tp)
  if (ncontrols == 0L || ncases == 0L) {
    return(NULL)
  }
  # One point per value that was drawn
  drawn <- which(fp > 0L | tp > 0L)
  fp <- cumsum(fp)[drawn]
  tp <- cumsum(tp)[drawn]
  values <- sorted$values[drawn]
  drawn <- NULL
  se <- c(0, roc_utils_weighted_rate(tp, ncases, scale))
  tp <- NULL
  sp <- c(scale, roc_utils_weighted_rate(ncontrols - fp, ncontrols, scale))
  fp <- NULL
  if (direction == "<") {
    se <- rev(se)
    sp <- rev(sp)
    values <- rev(values)
  }
  list(thresholds = roc_utils_thresholds_numeric(values, direction), se = se, sp = sp)
}

# The ROC curve of a resample (roc_utils_resample()) drawn with 'idx', with
# every field consistent with the resampled data. Returns a 'roc' ready for
# auc(), coords() or smooth().
# resampled = NULL, for a sorted curve (roc_utils_sort_for_resampling()):
# the curve has the points of the resample and no observations, as auc()
# takes it. Returns NULL for a resample without controls or without cases.
roc_utils_resampled_roc <- function(roc, resampled, idx) {
  if (is.null(roc$sorted)) {
    weights <- roc_utils_class_weights(resampled)
    points <- roc_utils_curve_points(resampled$controls, resampled$cases, roc$direction,
      scale = ifelse(roc$percent, 100, 1),
      weights.controls = weights$controls, weights.cases = weights$cases
    )
  } else {
    points <- roc_utils_resampled_points(roc$sorted, idx, roc$direction, ifelse(roc$percent, 100, 1))
    if (is.null(points)) {
      return(NULL)
    }
    roc$sorted <- NULL
  }
  # The clusters are those of the original observations
  roc$cluster <- roc$resampling.clusters <- NULL
  # Without a resample, these remove the observations of the curve
  roc$controls <- resampled$controls
  roc$cases <- resampled$cases
  roc$predictor <- resampled$predictor
  roc$response <- resampled$response
  roc$weights <- resampled$weights
  roc$thresholds <- points$thresholds
  roc$sensitivities <- points$se
  roc$specificities <- points$sp
  roc
}

##########  One replicate  ##########

# One bootstrap replicate of one curve, as boot() calls its statistic: the
# only place where a replicate can fail. Resamples 'roc', smooths the
# resample again with 'smoothing.args' if given (the smoothing.args of a
# smoothed curve), and returns statistic(curve, ...). Returns 'na', NA
# values with the shape of a successful replicate given by the caller, when:
#  - a non-stratified resample lost a class (no control or no case);
#  - the resample could not be smoothed;
#  - statistic() returned NULL (no value defined on this resample, such as
#    coords "best" with no point in the partial AUC range).
# Errors in statistic() itself propagate. The caller then drops the NA
# replicates once, with one warning (roc_utils_drop_na_replicates()).
# With curve = FALSE, statistic() gets the resampled observations
# (roc_utils_resample()) instead of a curve, for ci_thresholds_curve().
# observations = FALSE: statistic() reads only the points of the curve
# (bootstrap.auc()), see bootstrap.resampled.curve().
bootstrap.replicate <- function(n, roc, stratified, statistic, ..., na, smoothing.args = NULL, curve = TRUE,
                                observations = TRUE) {
  resampled <- bootstrap.resampled.curve(roc, stratified, smoothing.args, curve = curve, observations = observations)
  if (is.null(resampled)) {
    return(na)
  }
  value <- statistic(resampled, ...)
  if (is.null(value)) na else value
}

# The resampled curve of a replicate, or NULL if it cannot be built.
# 'idx' lets paired curves share their resample (bootstrap.test.replicate).
# observations = FALSE: the caller reads only the points of the curve. The
# resampled observations are then not built for a sorted curve
# (roc_utils_sort_for_resampling()) that is not smoothed again: its points
# are counted without them.
bootstrap.resampled.curve <- function(roc, stratified, smoothing.args = NULL,
                                      idx = roc_utils_resample_idx(roc, stratified),
                                      curve = TRUE, observations = TRUE) {
  if (curve && !observations && !is.null(roc$sorted) && is.null(smoothing.args)) {
    return(roc_utils_resampled_roc(roc, NULL, idx))
  }
  resampled <- roc_utils_resample(roc, stratified, idx)
  if (length(resampled$controls) == 0 || length(resampled$cases) == 0) {
    return(NULL)
  }
  if (!curve) {
    return(resampled)
  }
  resampled <- roc_utils_resampled_roc(roc, resampled, idx)
  if (is.null(smoothing.args)) {
    return(resampled)
  }
  # Smoothers fail on some resamples (too few distinct values, fits that do
  # not converge): only the smoothing errors make the replicate NA
  tryCatch(roc_utils_resmooth(resampled, smoothing.args), error = function(e) NULL)
}

# Drop the replicates that produced NA and warn once.
#
# A resampled curve is occasionally degenerate -- a class can vanish from a
# non-stratified resample, and a smoother can fail to converge -- and the
# convention throughout pROC is to ignore those replicates rather than fail.
#
# 'x' is either a vector with one value per replicate, or a matrix. For a
# matrix, 'margin' says which dimension indexes the replicates: 1 for one row
# per replicate (ci_rates()), 2 for one column per replicate (the paired
# statistics of cov and roc.test). A replicate is always dropped whole, so
# that paired statistics stay aligned -- getting this margin wrong silently
# discarded a whole statistic instead of a replicate.
# 'ignore' flags, along the other dimension, the statistics that are NA in
# every replicate because they were requested for a missing value (NA 'x' in
# ci_rates() or ci_thresholds_curve()): they do not make a replicate NA.
roc_utils_drop_na_replicates <- function(x, margin = 1L, ignore = FALSE) {
  if (is.matrix(x)) {
    bad <- apply(x, margin, function(replicate) anyNA(replicate[!ignore]))
  } else {
    bad <- is.na(x)
  }
  if (!any(bad)) {
    return(x)
  }
  warning(sprintf(
    "%i NA value(s) produced during bootstrap were ignored.", sum(bad)
  ), call. = FALSE)
  if (!is.matrix(x)) {
    x[!bad]
  } else if (margin == 1L) {
    x[!bad, , drop = FALSE]
  } else {
    x[, !bad, drop = FALSE]
  }
}

##########  Statistics computed on each replicate  ##########

# AUC (confint, var, roc.test, cov). 'auc.args' are the partial AUC settings
# of the original curve (bootstrap.auc.args()). auc.roc() also serves
# smoothed curves.
bootstrap.auc <- function(curve, auc.args) {
  # as.numeric() drops the 'roc' attribute auc.roc() attaches: it is the whole
  # resampled curve, which no caller of a bootstrap replicate ever reads.
  as.numeric(do.call(auc.roc, c(list(curve), auc.args, allow.invalid.partial.auc.correct = TRUE)))
}

# The partial AUC settings of an auc object, as bootstrap.auc() takes them
bootstrap.auc.args <- function(auc) {
  attributes(auc)[intersect(names(attributes(auc)), c("partial.auc", "partial.auc.focus", "partial.auc.correct"))]
}

# SE at given SP and SP at given SE (ci_rates())
bootstrap.se <- function(curve, sp) {
  coords(curve, sp, input = "specificity", ret = "sensitivity")[, 1]
}
bootstrap.sp <- function(curve, se) {
  coords(curve, se, input = "sensitivity", ret = "specificity")[, 1]
}

# SE and SP at given thresholds (ci_thresholds_curve()): on the resampled
# observations, without building the whole curve
bootstrap.thresholds <- function(resampled, thresholds, direction) {
  weights <- roc_utils_class_weights(resampled)
  roc_utils_perfs_each(thresholds, resampled$controls, resampled$cases, direction, weights$controls, weights$cases)
}

# Coordinates (ci_coords_curve()). 'window' is the partial AUC range of a smoothed
# curve, where "best" is searched: the smoothing of the resample does not set
# it (roc_utils_resmooth() drops the AUC). An empirical resample keeps the auc
# of the original curve, and its range.
# precision.recall: x holds the recalls of coords(x = "precision-recall"),
# with its limit of the precision at recall 0.
bootstrap.coords <- function(curve, x, input, ret, best.method, best.weights,
                             best.policy, interpolate = "linear", window = NULL,
                             precision.recall = FALSE) {
  if (!is.null(window)) {
    # uncorrected: only the range is used
    curve$auc <- do.call(auc.roc, c(list(curve), window))
  }
  if (identical(x, "best") && !any(roc_utils_in_partial_auc(curve))) {
    # No point in the partial AUC range of this resample: NA replicate
    return(NULL)
  }
  if (is.numeric(x) && input %in% c("tn", "fp", "tp", "fn")) {
    # A count above the class size of this resample: NA, as coords() gives for an NA x
    empirical <- if (roc_utils_is_smoothed(curve)) attr(curve, "roc") else curve
    x[x > roc_utils_class_sizes(empirical)[[if (input %in% c("tn", "fp")) "controls" else "cases"]]] <- NA
  }
  res <- coords(curve,
    x = x, input = input, ret = ret,
    best.method = best.method, best.weights = best.weights,
    interpolate = interpolate
  )
  if (precision.recall && any(x == 0)) {
    # The point without any positive prediction is the last one
    pr <- coords(roc_utils_bare_curve(curve), "precision-recall", ret = ret)
    res[x == 0, ] <- pr[nrow(pr), ]
  }
  ci_coords_numeric_columns(enforce.best.policy.if.needed(res, x, best.policy))
}

# The NA replicate of ci_coords_curve()
bootstrap.coords.na <- function(x, ret) {
  as.data.frame(matrix(NA_real_, length(x), length(ret), dimnames = list(NULL, ret)))
}

##########  Two curves (roc.test, cov)  ##########

# One bootstrap replicate of a paired or unpaired comparison of two curves.
# Returns the statistic for each curve, or c(NA, NA) if either resampled curve
# could not be built. 'smoothing.args' holds the smoothing.args of each
# smoothed curve (roc1, roc2), NULL for an empirical curve. 'pairing': the
# positions of the observations of each patient in paired curves
# (roc_utils_pairing_for_resampling), NULL for unpaired curves.
bootstrap.test.replicate <- function(n, roc1, roc2, stratified, test, x, pairing, smoothing.args) {
  # Draw every index before building anything, so that the random stream
  # does not depend on which replicates fail. Paired curves must see the
  # same patients.
  if (is.null(pairing)) {
    idx1 <- roc_utils_resample_idx(roc1, stratified)
    idx2 <- roc_utils_resample_idx(roc2, stratified)
  } else {
    idx <- roc_utils_resample_paired_idx(pairing, stratified)
    idx1 <- idx[[1]]
    idx2 <- idx[[2]]
  }
  # The AUC reads only the points of the curves
  observations <- test != "boot"
  boot.roc1 <- bootstrap.resampled.curve(roc1, stratified, smoothing.args$roc1, idx1, observations = observations)
  boot.roc2 <- bootstrap.resampled.curve(roc2, stratified, smoothing.args$roc2, idx2, observations = observations)
  if (is.null(boot.roc1) || is.null(boot.roc2)) {
    return(c(NA_real_, NA_real_))
  }
  switch(test,
    sp = c(bootstrap.se(boot.roc1, x)[1], bootstrap.se(boot.roc2, x)[1]),
    se = c(bootstrap.sp(boot.roc1, x)[1], bootstrap.sp(boot.roc2, x)[1]),
    aupr = ,
    auprg = c(bootstrap.pr.statistic(boot.roc1, test), bootstrap.pr.statistic(boot.roc2, test)),
    c(bootstrap.auc(boot.roc1, bootstrap.auc.args(roc1$auc)), bootstrap.auc(boot.roc2, bootstrap.auc.args(roc2$auc)))
  )
}

# The AUC of each curve of a list of curves, or NA for the resampled curves
# that could not be built. 'smoothing.args' holds the smoothing.args of each
# smoothed curve, NULL for an empirical curve. 'pairing': the positions of
# the observations of each patient in paired curves
# (roc_utils_pairing_for_resampling), NULL for unpaired curves.
bootstrap.list.replicate <- function(n, rocs, smoothing.args, pairing, stratified, type = NULL) {
  # Draw every index before building anything, so that the random stream
  # does not depend on which replicates fail. Paired curves must see the
  # same patients.
  idx <- if (!is.null(pairing)) {
    roc_utils_resample_paired_idx(pairing, stratified)
  } else {
    lapply(rocs, roc_utils_resample_idx, stratified)
  }
  vapply(seq_along(rocs), function(i) {
    # The AUC reads only the points of the curve
    boot.roc <- bootstrap.resampled.curve(rocs[[i]], stratified, smoothing.args[[i]], idx[[i]],
      observations = !is.null(type)
    )
    if (is.null(boot.roc)) {
      NA_real_
    } else if (is.null(type)) {
      bootstrap.auc(boot.roc, bootstrap.auc.args(rocs[[i]]$auc))
    } else {
      bootstrap.pr.statistic(boot.roc, type)
    }
  }, numeric(1))
}

##########  AUC of one ROC curve (ci_auc_area())  ##########

ci_auc_bootstrap <- function(roc, conf.level, sides, boot.n, boot.stratified, progress = FALSE,
                             cl = NULL) {
  aucs <- roc_utils_drop_na_replicates(
    bootstrap.replicates(boot.n, bootstrap.replicate,
      roc = roc_utils_sort_for_resampling(roc, boot.stratified), stratified = boot.stratified,
      statistic = bootstrap.auc, auc.args = bootstrap.auc.args(roc$auc), na = NA_real_,
      observations = FALSE,
      FUN.VALUE = NA_real_, progress = progress, cl = cl
    )
  )
  roc_utils_ci_quantile(aucs, conf.level, sides, roc_utils_auc_range(roc$auc))
}

##########  Area under the PR or PRG curve  ##########

# The area under the PR or PRG curve ('type': "aupr" or "auprg") of a curve,
# on the scale of the curve
bootstrap.pr.statistic <- function(curve, type) {
  roc_utils_pr_statistic(type)(curve) * ifelse(curve$percent, 100, 1)
}

# The areas of the resampled curves of 'area', an aupr or auprg object,
# without the NA replicates (ci.aupr, ci.auprg, var), or with another
# 'statistic' of the same arguments
bootstrap.pr.area <- function(area, boot.n, boot.stratified, progress = FALSE, cl = NULL,
                              statistic = bootstrap.pr.statistic, na = NA_real_) {
  roc_utils_drop_na_replicates(
    bootstrap.replicates(boot.n, bootstrap.replicate,
      roc = roc_utils_sort_for_resampling(attr(area, "roc"), boot.stratified), stratified = boot.stratified,
      statistic = statistic, type = class(area), na = na,
      FUN.VALUE = na, progress = progress, cl = cl
    ),
    margin = 2L
  )
}

# The area with its value without discrimination, for the test of one area
bootstrap.pr.test <- function(curve, type) {
  c(bootstrap.pr.statistic(curve, type), roc_utils_pr_null(curve, type))
}

# "best" can match several points; the policy decides which one the replicate
# contributes. Only reachable when x is the single value "best".
enforce.best.policy.if.needed <- function(res, x, best.policy) {
  if (length(x) == 1 && x == "best" && nrow(res) != 1) {
    enforce.best.policy(res, best.policy)
  } else {
    res
  }
}
