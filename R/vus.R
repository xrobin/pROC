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

# Volume under the ROC surface (VUS) of a single marker on ordered classes
# (Nakas & Yiannoutsos 2004): the probability that k observations, one of
# each class, are in the order of the classes. The object mirrors 'aupr': a
# number with the multiclass curve in attr(, "roc") and its scale in
# attr(, "percent").

vus <- function(roc) {
  UseMethod("vus")
}

vus.ordered.multiclass.roc <- function(roc) {
  data <- vus_data(roc)
  volume <- vus_value(data, multiclass_rows(roc)) * ifelse(roc$percent, 100, 1)
  attr(volume, "percent") <- roc$percent
  attr(volume, "roc") <- roc_utils_bare_curve(roc)
  class(volume) <- "vus"
  volume
}

vus.multiclass.roc <- vus.mv.multiclass.roc <- function(roc) {
  stop("'vus' needs a multiclass ROC curve of ordered classes: build it with a single predictor and ordered = TRUE.", call. = FALSE)
}

# The order of the predictor across the levels of an ordered multiclass
# curve: "<" if it increases from the first level to the last one, ">" if it
# decreases. It is the direction of all its pairwise curves.
vus_direction <- function(mc) {
  mc$rocs[[1]]$direction
}

# The data of the VUS of a multiclass curve, for each row of its data: the
# index of its level ('class') and the rank of its predictor among the
# distinct values ('rank', increasing in the order of the classes), with the
# number of levels 'k' and of distinct values 'values', and the 'direction'.
vus_data <- function(mc) {
  direction <- vus_direction(mc)
  values <- sort(unique(mc$predictor[multiclass_rows(mc)]))
  rank <- match(mc$predictor, values)
  if (direction == ">") {
    rank <- length(values) + 1L - rank
  }
  list(
    class = match(mc$response, mc$levels), rank = rank, k = length(mc$levels), values = length(values),
    direction = direction
  )
}

# The number of observations of each class (rows) with each rank (columns)
# among the rows 'rows' of the data of vus_data()
vus_counts <- function(data, rows) {
  matrix(tabulate((data$rank[rows] - 1L) * data$k + data$class[rows], data$k * data$values), nrow = data$k)
}

# Counts the ordered k-tuples of the 'counts' of vus_counts(), one
# observation per class, with ties as in Nakas & Yiannoutsos (2004, p. 3440,
# and p. 3441 "in analogy" for more than three classes):
# a tuple in non-decreasing order counts 1 / (m1! m2! ...), where m1, m2, ...
# are the lengths of its runs of tied observations (1/2 if X1 = X2 < X3 or
# X1 < X2 = X3, 1/6 if X1 = X2 = X3). A tuple is a chain of runs: classes
# a..b at one value, above the chain of the classes before a.
# Returns below[[j + 1]]: for each value, j! times the count of the chains of
# the first j classes strictly below it (1 without class), and 'total', k!
# times the count of the tuples. The counts are multiplied by factorials to
# stay whole numbers (exact up to 2^53): a chain of j classes weighs
# j! / (m1! m2! ...), a multinomial coefficient.
vus_chains_below <- function(counts) {
  k <- nrow(counts)
  values <- ncol(counts)
  below <- vector("list", k + 1)
  below[[1]] <- rep(1, values)
  for (j in seq_len(k)) {
    # the chains ending with a run of the classes (j - m + 1)..j at each value
    ending <- numeric(values)
    run <- rep(1, values)
    for (m in seq_len(j)) {
      run <- run * counts[j - m + 1, ]
      ending <- ending + choose(j, m) * run * below[[j - m + 1]]
    }
    below[[j + 1]] <- c(0, cumsum(ending)[-values])
  }
  list(below = below, total = sum(ending))
}

# The VUS of the rows 'rows' of the data of vus_data(), in fraction: the
# mean of the ordering kernel over all the k-tuples (Nakas & Yiannoutsos
# 2004, eq. 3 and 4). NA if a class has no observation.
vus_value <- function(data, rows) {
  counts <- vus_counts(data, rows)
  tuples <- prod(rowSums(counts))
  if (tuples == 0) {
    return(NA_real_)
  }
  # all the tuples in order without ties: exactly 1, whatever their number
  present <- (counts > 0) + 0
  if (all(max.col(present, "last")[-data$k] < max.col(present, "first")[-1])) {
    return(1)
  }
  vus_chains_below(counts)$total / factorial(data$k) / tuples
}

# The placements of the observations of each level of a multiclass curve in
# its VUS, in fraction: the mean of the ordering kernel over the tuples of
# the observation, as the placements of DeLong et al. (1988) in the AUC. A
# list named by level, in the order of the rows of the data.
vus_placements <- function(mc) {
  data <- vus_data(mc)
  rows <- multiclass_rows(mc)
  counts <- vus_counts(data, rows)
  k <- data$k
  sizes <- rowSums(counts)
  below <- vus_chains_below(counts)$below
  # above[[j + 1]]: the chains of the last j classes strictly above each value
  above <- lapply(vus_chains_below(counts[k:1, data$values:1, drop = FALSE])$below, rev)
  placements <- lapply(seq_len(k), function(j) {
    # k! times the count of the tuples through an observation of class j at
    # each value: its run is the classes a..b, between the chains of the
    # classes before a and after b
    through <- numeric(data$values)
    for (a in seq_len(j)) {
      for (b in j:k) {
        run <- rep(1, data$values)
        for (class in setdiff(a:b, j)) {
          run <- run * counts[class, ]
        }
        multinomial <- factorial(k) / (factorial(a - 1) * factorial(b - a + 1) * factorial(k - b))
        through <- through + multinomial * run * below[[a]] * above[[k - b + 1]]
      }
    }
    class.rows <- rows[data$class[rows] == j]
    through[data$rank[class.rows]] / factorial(k) / prod(sizes[-j])
  })
  names(placements) <- mc$levels
  placements
}

##########  Methods of the volumes: VUS and HUM  ##########

# What differs between the volumes: the data and the value of the volume on
# rows of the data (see vus_data() and vus_value()), the methods of the
# variance, and the names
volume_type <- function(volume) {
  switch(class(volume)[1],
    vus = list(data = vus_data, value = vus_value, methods = c("delong", "bootstrap"), label = "VUS", object = "ROC surface"),
    hum = list(data = hum_data, value = hum_value, methods = "bootstrap", label = "HUM", object = "ROC manifold")
  )
}

# The multiclass curve of a volume, with its type and, with 'data', the data
# of the volume. An observation that is not in the volume has no predictor
# (hum: a missing score in one column).
volume_curve <- function(volume, mc = roc_utils_curve_of_area(volume), data = TRUE) {
  type <- volume_type(volume)
  if (inherits(volume, "hum")) {
    levels <- as.character(mc$levels)
    mc$predictor[!stats::complete.cases(as.matrix(mc$predictor[, levels, drop = FALSE])), levels] <- NA
  }
  mc$volume <- c(type, if (data) list(values = type$data(mc)))
  mc
}

# The volume of a curve of volume_curve() on the rows 'idx' of its data, on
# the scale of the curve, for the bootstrap (see multiclass_resampled_auc)
volume_resampled <- function(mc, idx) {
  mc$volume$value(mc$volume$values, idx) * ifelse(mc$percent, 100, 1)
}

# The method of confint, var, cov and roc.test for a volume
volume_method <- function(volume, method) {
  type <- volume_type(volume)
  tryCatch(match.arg(method, type$methods), error = function(e) {
    if (length(type$methods) > 1) {
      stop(e)
    }
    stop(sprintf("Only method = \"bootstrap\" is available for the %s.", type$label), call. = FALSE)
  })
}

# The bootstrap replicates of the volume of each of the curves 'mcs' (of
# volume_curve()), one row per curve and one column per replicate
volume_bootstrap <- function(mcs, boot.n, boot.stratified, paired = FALSE, progress = FALSE, cl = NULL) {
  bootstrap.multiclass(mcs, boot.n, boot.stratified, paired = paired, progress = progress, cl = cl, statistic = volume_resampled)
}

# Whether a volume is 1: no variance
volume_is_perfect <- function(volume) {
  isTRUE(as.numeric(volume) == ifelse(attr(volume, "percent"), 100, 1))
}

# The warning of 'fun' for a volume of 1
volume_warn_perfect <- function(volume, fun, consequence, two = FALSE) {
  type <- volume_type(volume)
  objects <- if (two) paste0("two ", type$object, "s") else paste("a", type$object)
  warning(sprintf("%s() of %s with %s == 1 %s and can be misleading.", fun, objects, type$label, consequence), call. = FALSE)
}

# The volume of uninformative predictions, on the scale of the volume: 1/k!
# (Nakas & Yiannoutsos 2004, p. 3441; Li & Fine 2008, p. 569-570)
volume_chance <- function(volume) {
  ifelse(attr(volume, "percent"), 100, 1) / factorial(length(attr(volume, "roc")$levels))
}

volume_var <- function(volume, method, boot.n, boot.stratified, progress, cl) {
  method <- volume_method(volume, method)
  if (method == "bootstrap") {
    boot.n <- roc_utils_check_boot_n(boot.n)
  }
  mc <- volume_curve(volume)
  if (volume_is_perfect(volume)) {
    volume_warn_perfect(volume, "var", "is always 0")
  }
  if (method == "delong") {
    return(multiclass_delong_cov(vus_placements(mc)) * ifelse(mc$percent, 100^2, 1))
  }
  var(volume_bootstrap(list(mc), boot.n, boot.stratified, progress = progress, cl = cl)[1, ])
}

var.vus <- function(vus, method = c("delong", "bootstrap"), boot.n = 2000, boot.stratified = TRUE,
                    progress = getOption("pROCProgress", interactive()), cl = NULL, ...) {
  chkDots(...)
  volume_var(vus, method, boot.n, boot.stratified, progress, cl)
}

var.hum <- function(hum, method = "bootstrap", boot.n = 2000, boot.stratified = TRUE,
                    progress = getOption("pROCProgress", interactive()), cl = NULL, ...) {
  chkDots(...)
  volume_var(hum, method, boot.n, boot.stratified, progress, cl)
}

# A volume is compared with another volume of the same class
volume_stop_if_other <- function(roc1, roc2, fun) {
  if (!inherits(roc2, class(roc1))) {
    stop(sprintf("'%s' compares a '%s' object with another '%s' object.", fun, class(roc1), class(roc1)), call. = FALSE)
  }
}

# The curves (of volume_curve()) of two volumes as roc.test and cov compare
# them: on the observations they share if they are paired ('paired' of the
# value)
volume_two_curves <- function(volume1, volume2, paired) {
  # the curves are checked before the pairing is told
  mcs <- multiclass_two_curves(volume_curve(volume1, data = FALSE), volume_curve(volume2, data = FALSE), paired)
  mcs[[1]] <- volume_curve(volume1, mcs[[1]])
  mcs[[2]] <- volume_curve(volume2, mcs[[2]])
  mcs
}

are.paired.vus <- are.paired.hum <- function(roc1, roc2, ...) {
  chkDots(...)
  inherits(roc2, class(roc1)) && !is.null(multiclass_pair(volume_curve(roc1, data = FALSE), volume_curve(roc2, data = FALSE)))
}

cov.vus <- function(roc1, roc2, method = c("delong", "bootstrap"),
                    boot.n = 2000, boot.stratified = TRUE, boot.return = FALSE,
                    progress = getOption("pROCProgress", interactive()),
                    paired = NULL, cl = NULL, ...) {
  chkDots(...)
  method <- volume_method(roc1, method)
  paired <- roc_utils_check_paired(paired)
  if (method == "bootstrap") {
    boot.n <- roc_utils_check_boot_n(boot.n)
  }
  volume_stop_if_other(roc1, roc2, "cov")
  mcs <- volume_two_curves(roc1, roc2, paired)
  roc_utils_pr_warn_percent(mcs[1:2])
  if (!mcs$paired) {
    return(0)
  }
  if (volume_is_perfect(roc1) && volume_is_perfect(roc2)) {
    volume_warn_perfect(roc1, "cov", "is always 0", two = TRUE)
  }
  if (method == "delong") {
    covariance <- multiclass_delong_cov(vus_placements(mcs[[1]]), vus_placements(mcs[[2]]))
    return(covariance * ifelse(mcs[[1]]$percent, 100, 1) * ifelse(mcs[[2]]$percent, 100, 1))
  }
  volumes <- volume_bootstrap(mcs[1:2], boot.n, boot.stratified, paired = TRUE, progress = progress, cl = cl)
  cov <- stats::cov(volumes[1, ], volumes[2, ])
  if (boot.return) {
    attr(cov, "resampled.values") <- volumes
  }
  cov
}

# Tests of the volumes: of two volumes (Nakas & Yiannoutsos 2004, eq. 6), or
# of one volume against that of uninformative predictions, 1/k! (eq. 5)
roc.test.vus <- function(roc1, roc2, method = c("delong", "bootstrap"),
                         alternative = c("two.sided", "less", "greater"),
                         paired = NULL, boot.n = 2000, boot.stratified = TRUE,
                         progress = getOption("pROCProgress", interactive()),
                         conf.level = 0.95, cl = NULL, ...) {
  chkDots(...)
  method <- volume_method(roc1, method)
  alternative <- match.arg(alternative)
  paired <- roc_utils_check_paired(paired)
  roc_test_check_conf_level(conf.level)
  if (method == "bootstrap") {
    boot.n <- roc_utils_check_boot_n(boot.n)
  }
  type <- volume_type(roc1)
  htest <- list(
    parameter = if (method == "bootstrap") c(boot.n = boot.n, boot.stratified = boot.stratified),
    alternative = alternative,
    data.names = roc_test_data_names(substitute(roc1), if (!missing(roc2)) substitute(roc2))
  )
  htest$data.name <- htest$data.names # the standard htest element
  name <- if (method == "delong") "DeLong's" else "Bootstrap"
  # as roc.test of ROC curves: Z for the DeLong test of one or two paired volumes
  statistic <- if (method == "delong") "Z" else "D"
  if (missing(roc2)) {
    if (isTRUE(paired)) {
      stop("'roc2' is missing for paired test")
    }
    d <- as.numeric(roc1)
    sig <- sqrt(volume_var(roc1, method, boot.n, boot.stratified, progress, cl))
    htest$estimate <- htest$null.value <- stats::setNames(d, type$label)
    htest$null.value[] <- volume_chance(roc1)
    d <- d - volume_chance(roc1)
    htest$method <- paste(name, "test for one", type$object)
    htest$roc1 <- attr(roc1, "roc")
  } else {
    volume_stop_if_other(roc1, roc2, "roc.test")
    if (length(attr(roc1, "roc")$levels) != length(attr(roc2, "roc")$levels)) {
      warning(sprintf(
        "The two %ss have different numbers of classes: their chance levels differ and their difference can be misleading.",
        type$label
      ), call. = FALSE)
    }
    mcs <- volume_two_curves(roc1, roc2, paired)
    if (!mcs$paired) {
      statistic <- "D"
    }
    roc_utils_pr_warn_percent(mcs[1:2])
    if (volume_is_perfect(roc1) && volume_is_perfect(roc2)) {
      volume_warn_perfect(roc1, "roc.test", "has always p.value = 1", two = TRUE)
    }
    # the volumes of the curves as they are compared, on their scales
    scales <- ifelse(c(mcs[[1]]$percent, mcs[[2]]$percent), 100, 1)
    estimate <- c(volume_resampled(mcs[[1]], multiclass_rows(mcs[[1]])), volume_resampled(mcs[[2]], multiclass_rows(mcs[[2]])))
    d <- estimate[1] - estimate[2]
    if (method == "delong") {
      V1 <- vus_placements(mcs[[1]])
      V2 <- vus_placements(mcs[[2]])
      variance <- multiclass_delong_cov(V1) * scales[1]^2 + multiclass_delong_cov(V2) * scales[2]^2 -
        if (mcs$paired) 2 * multiclass_delong_cov(V1, V2) * prod(scales) else 0
      sig <- sqrt(variance)
    } else {
      volumes <- volume_bootstrap(mcs[1:2], boot.n, boot.stratified, paired = mcs$paired, progress = progress, cl = cl)
      sig <- sd(volumes[1, ] - volumes[2, ])
    }
    htest$estimate <- stats::setNames(estimate, paste(type$label, "of", c("roc1", "roc2")))
    htest$null.value <- stats::setNames(0, paste("difference in", type$label))
    htest$method <- paste0(name, " test for two ", if (mcs$paired) "correlated ", type$object, "s")
    mcs[[1]]$volume <- mcs[[2]]$volume <- NULL
    htest$roc1 <- roc_utils_bare_curve(mcs[[1]])
    htest$roc2 <- roc_utils_bare_curve(mcs[[2]])
  }
  stat <- roc_test_normal_stat(d, sig)
  htest$statistic <- stats::setNames(stat, statistic)
  htest$p.value <- roc_test_normal_pvalue(stat, alternative)
  htest$conf.int <- roc_test_ci_normal(d + unname(htest$null.value), sig, conf.level, alternative)
  class(htest) <- "htest"
  htest
}

cov.hum <- cov.vus
roc.test.hum <- roc.test.vus
formals(cov.hum)$method <- formals(roc.test.hum)$method <- "bootstrap"

##########  ROC surface of three classes  ##########

# The ROC surface of a VUS of three classes (Nakas & Yiannoutsos 2004,
# p. 3439-3440): two ordered thresholds c1 <= c2 assign an observation to the
# first class below c1, to the second one between them and to the third one
# above c2 (with direction "<"; the first class is above c1 with ">"), and
# give the three true class fractions (F1(c1), F2(c2) - F2(c1), 1 - F3(c2)).
# Returns:
# - thresholds: the thresholds, as those of a ROC curve, from the one that
#   assigns no observation to the first class to the one that assigns all;
# - below: the number of observations of each class (rows) on the side of
#   the first class of each threshold (columns);
# - sizes: the number of observations of each class;
# - scale: 100 in percent, 1 otherwise.
vus_surface <- function(mc) {
  if (length(mc$levels) != 3) {
    stop("The ROC surface is only available for three classes.", call. = FALSE)
  }
  data <- vus_data(mc)
  rows <- multiclass_rows(mc)
  counts <- vus_counts(data, rows)
  predictor <- mc$predictor[rows]
  thresholds <- roc_utils_thresholds(if (is.factor(predictor)) droplevels(predictor) else predictor, data$direction)
  if (is.factor(predictor)) {
    # the thresholds of the levels in use, with all the levels of the curves
    thresholds <- factor(thresholds, levels = levels(roc_utils_thresholds(predictor, data$direction)), ordered = TRUE)
  }
  list(
    thresholds = if (data$direction == ">") rev(thresholds) else thresholds,
    below = t(apply(cbind(0, counts), 1, cumsum)),
    sizes = rowSums(counts),
    scale = ifelse(mc$percent, 100, 1),
    levels = mc$levels
  )
}

# The points of the ROC surface: one row per pair of thresholds
coords.ordered.multiclass.roc <- function(roc, ...) {
  if (...length() > 0) {
    stop("'coords' of ordered classes returns all the points of the ROC surface and takes no other argument.", call. = FALSE)
  }
  surface <- vus_surface(roc)
  count <- length(surface$thresholds)
  first <- rep(seq_len(count), times = count:1)
  second <- sequence(count:1, from = seq_len(count))
  # a single rounding, as the points of a ROC curve
  data.frame(
    threshold1 = surface$thresholds[first],
    threshold2 = surface$thresholds[second],
    tcf1 = surface$scale * surface$below[1, first] / surface$sizes[1],
    tcf2 = surface$scale * (surface$below[2, second] - surface$below[2, first]) / surface$sizes[2],
    tcf3 = surface$scale * (surface$sizes[3] - surface$below[3, second]) / surface$sizes[3]
  )
}

# The grid of the ROC surface for persp(): the true class fraction of the
# second class (z) over those of the first (x) and of the third one (y)
# (Nakas & Yiannoutsos 2004, eq. 1). Each true class fraction of the first
# class is taken at its first threshold and each one of the third class at
# its last one, where that of the second class is the highest.
vus_surface_grid <- function(surface) {
  first <- which(!duplicated(surface$below[1, ]))
  # by increasing true class fraction of the third class
  second <- rev(which(!duplicated(surface$below[3, ], fromLast = TRUE)))
  tcf2 <- pmax(outer(surface$below[2, first], surface$below[2, second], function(first, second) second - first), 0)
  list(
    x = surface$scale * surface$below[1, first] / surface$sizes[1],
    y = surface$scale * (surface$sizes[3] - surface$below[3, second]) / surface$sizes[3],
    z = surface$scale * tcf2 / surface$sizes[2]
  )
}

# The ROC surface of three ordered classes with persp(): returns its viewing
# transformation, invisibly. The pairwise curves with another number of
# classes.
plot.ordered.multiclass.roc <- function(x, ..., xlab = labels[1], ylab = labels[3], zlab = labels[2],
                                        xlim = limits, ylim = limits, zlim = limits,
                                        theta = 135, phi = 25, ticktype = "detailed") {
  if (length(x$levels) != 3) {
    return(NextMethod())
  }
  surface <- vus_surface(x)
  labels <- paste0("True class fraction of ", surface$levels, ifelse(surface$scale == 100, " (%)", ""))
  limits <- c(0, surface$scale)
  grid <- vus_surface_grid(surface)
  invisible(persp(
    x = grid$x, y = grid$y, z = grid$z,
    xlim = xlim, ylim = ylim, zlim = zlim,
    xlab = xlab, ylab = ylab, zlab = zlab, theta = theta, phi = phi, ticktype = ticktype, ...
  ))
}
