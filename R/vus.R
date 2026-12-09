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

# Volume under the ROC surface (VUS) of a single marker on k ordered classes:
# the probability that k observations, one of each class, are in the order of
# the classes (Nakas & Yiannoutsos 2004, eq. 3 and 4). The object mirrors
# 'aupr': a number with the multiclass curve in attr(, "roc") and its scale
# in attr(, "percent").

vus <- function(roc) {
  UseMethod("vus")
}

vus.multiclass.roc <- function(roc) {
  if (roc$versus != "one") {
    stop("'vus' needs one-vs-one curves ('versus = \"one\"').", call. = FALSE)
  }
  directions <- vapply(roc$rocs, `[[`, character(1), "direction")
  if (length(unique(directions)) > 1) {
    pairs <- split(names(roc$rocs), directions)
    name <- substitute(roc)
    stop(sprintf(
      "The curves of %s have different directions (%s): build it with 'direction = \"<\"' or 'direction = \">\"'.",
      if (is.name(name)) sprintf("'%s'", as.character(name)) else "the multiclass curve",
      paste(sprintf("'%s' for %s", names(pairs), vapply(pairs, paste, character(1), collapse = ", ")), collapse = "; ")
    ), call. = FALSE)
  }
  vus_object(roc)
}

vus.mv.multiclass.roc <- function(roc) {
  stop("'vus' needs a multiclass curve of a single predictor, not one with a 'predictor' column per class.", call. = FALSE)
}

# The vus object of the multiclass curve 'mc', on its scale
vus_object <- function(mc) {
  value <- vus_tables(mc)$vus * ifelse(mc$percent, 100, 1)
  attr(value, "percent") <- mc$percent
  attr(value, "roc") <- mc
  class(value) <- "vus"
  value
}

# The VUS of the multiclass curve 'mc' and the tables it is computed from, on
# the distinct values of the predictor sorted in the order of the classes
# (by 'direction'), one row per value and one column per class:
# - w: the number (or weight) of the observations of each class at each value;
# - below: the sum, over the tuples of the classes before the class with all
#   their values below the value, of the kernel times the product of the
#   numbers (1 for the first class);
# - above: the same for the classes after the class, with all their values
#   above the value (1 for the last class);
# - totals: the number (or weight) of the observations of each class;
# - vus: the VUS, in fraction: the sum of the kernel over all the tuples,
#   divided by the product of the totals. It is computed on counts, exact
#   without weights.
# The kernel of a tuple is the probability that breaking its ties at random
# puts it in the order of the classes (Scurfield 1996, p. 258): the product of
# 1 / m! over its groups of m tied values if these are in increasing order, 0
# otherwise. With three classes it is 1/2 for two tied values and 1/6 for
# three (Nakas & Yiannoutsos 2004, p. 3440).
vus_tables <- function(mc) {
  rows <- multiclass_rows(mc)
  x <- xtfrm(mc$predictor[rows])
  if (mc$rocs[[1]]$direction == ">") {
    x <- -x
  }
  values <- sort(unique(x))
  k <- length(mc$levels)
  class <- match(mc$response[rows], mc$levels)
  weights <- if (is.null(mc$weights)) rep(1, length(rows)) else mc$weights[rows]
  w <- tapply(weights, list(factor(match(x, values), seq_along(values)), factor(class, seq_len(k))), sum, default = 0)
  # The tuples of the classes i to j tied at a value: the product of their
  # numbers over m! (m = j - i + 1)
  tied <- function(i, j) Reduce(`*`, lapply(i:j, function(c) w[, c])) / factorial(j - i + 1)
  # Sum of the kernel over the tuples of the classes up to j with the value
  # of class j at each value ('at'), and strictly below it ('below')
  below <- matrix(1, nrow(w), k + 1)
  for (j in seq_len(k)) {
    at <- 0
    for (i in seq_len(j)) {
      at <- at + below[, i] * tied(i, j)
    }
    below[, j + 1] <- cumsum(at) - at
  }
  totals <- colSums(w)
  vus <- sum(at) / prod(totals)
  above <- matrix(1, nrow(w), k + 1)
  for (i in rev(seq_len(k))) {
    at <- 0
    for (j in i:k) {
      at <- at + tied(i, j) * above[, j + 1]
    }
    above[, i] <- rev(cumsum(rev(at))) - at
  }
  list(
    w = w, below = below[, seq_len(k), drop = FALSE], above = above[, 1 + seq_len(k), drop = FALSE],
    totals = totals, vus = vus, x = x, class = class, values = values
  )
}

# The centred placements of the observations of each class in the VUS of
# 'mc', in fraction, named by the levels: the mean of the kernel over the
# tuples of the other classes, minus the VUS. These are the structural
# components of Sen (1960, eq. 2.15 and 2.16) of the VUS as a k-sample
# U-statistic, as DeLong et al. (1988, p. 840) use them for the AUC.
vus_placements <- function(mc) {
  tables <- vus_tables(mc)
  k <- length(tables$totals)
  # the classes i to j tied at a value, without the observation of class c
  tied.without <- function(i, j, c) {
    others <- setdiff(i:j, c)
    Reduce(`*`, lapply(others, function(l) tables$w[, l]), 1) / factorial(j - i + 1)
  }
  value <- match(tables$x, tables$values)
  placements <- lapply(seq_len(k), function(c) {
    at <- 0
    for (i in seq_len(c)) {
      for (j in c:k) {
        at <- at + tables$below[, i] * tied.without(i, j, c) * tables$above[, j]
      }
    }
    unname(at[value[tables$class == c]]) / prod(tables$totals[-c]) - tables$vus
  })
  names(placements) <- mc$levels
  placements
}

# Whether the classes of 'mc' are perfectly ordered: a VUS of 1, without
# variance
vus_is_perfect <- function(mc) {
  tables <- vus_tables(mc)
  ranges <- vapply(split(tables$x, tables$class), range, numeric(2))
  all(ranges[2, -ncol(ranges)] < ranges[1, -1])
}

# The VUS of a multiclass curve on the rows 'idx' of its data, in fraction:
# the statistic of bootstrap.multiclass. NA if the curve cannot be built.
vus_resampled <- function(mc, idx) {
  resampled <- multiclass_resample(mc, idx)
  if (is.null(resampled)) NA_real_ else vus_tables(resampled)$vus
}

# The method of confint, var, cov and roc.test for the multiclass curves
# 'mcs' of VUS: DeLong unless they have observation weights
vus_method <- function(method, mcs) {
  weighted <- !all(vapply(mcs, function(mc) is.null(mc$weights), logical(1)))
  if (is.null(method)) {
    return(if (weighted) "bootstrap" else "delong")
  }
  method <- match.arg(method, c("delong", "bootstrap"))
  if (method == "delong" && weighted) {
    stop(roc_utils_no_delong("ROC curves with observation weights"), call. = FALSE)
  }
  method
}

# The methods taking two VUS, and var, take no further argument
vus_stop_if_dots <- function(...) {
  if (...length() > 0) {
    stop("Unused arguments in '...'.", call. = FALSE)
  }
}

# The scale of the VUS of a multiclass curve
vus_scale <- function(mc) {
  ifelse(mc$percent, 100, 1)
}

print.vus <- function(x, digits = max(3, getOption("digits") - 3), ...) {
  mc <- attr(x, "roc")
  percent <- ifelse(attr(x, "percent"), "%", "")
  cat("Volume under the ROC surface: ", signif(x, digits = digits), percent,
    " (", paste(mc$levels, collapse = paste0(" ", mc$rocs[[1]]$direction, " ")),
    "; chance level ", signif(vus_scale(mc) / factorial(length(mc$levels)), digits = digits), percent, ")\n",
    sep = ""
  )
  invisible(x)
}

confint.vus <- function(object, parm = "vus", level = 0.95, ...,
                        method = NULL,
                        boot.n = 2000,
                        boot.stratified = TRUE,
                        sides = c("two.sided", "lower", "upper"),
                        progress = getOption("pROCProgress", interactive()),
                        cl = NULL) {
  roc_utils_confint_check(level, ...)
  chkDots(...)
  sides <- match.arg(sides)
  if (!is.null(method)) {
    method <- match.arg(method, c("delong", "bootstrap"))
  }
  parm <- roc_utils_confint_parm(parm, NULL, "vus")
  cis <- list()
  if (length(parm$of)) {
    cis$vus <- ci_vus(object, level, method, boot.n, boot.stratified, sides, progress, cl)
  }
  roc_utils_confint_result(parm, level, cis)
}

# The CI of a VUS: the normal interval with the DeLong-type variance, or the
# percentiles of the bootstrap
ci_vus <- function(vus, conf.level, method, boot.n, boot.stratified, sides, progress, cl) {
  mc <- attr(vus, "roc")
  method <- vus_method(method, list(mc))
  if (vus_is_perfect(mc)) {
    warning("confint() of a VUS of 1 always gives null intervals, which can be misleading.", call. = FALSE)
  }
  scale <- vus_scale(mc)
  if (method == "delong") {
    variance <- multiclass_delong_cov(vus_placements(mc))
    ci <- if (is.na(variance)) {
      # a single observation in a class: no variance (as ci_auc_delong)
      rep(NA_real_, 3)
    } else {
      roc_utils_normal_ci(as.numeric(vus) / scale, sqrt(variance), conf.level, sides) * scale
    }
  } else {
    boot.n <- roc_utils_check_boot_n(boot.n)
    vuses <- bootstrap.multiclass(list(mc), boot.n, boot.stratified, progress = progress, cl = cl, statistic = vus_resampled)
    ci <- roc_utils_ci_quantile(vuses[1, ] * scale, conf.level, sides, c(0, scale))
  }
  attr(ci, "conf.level") <- conf.level
  attr(ci, "sides") <- sides
  attr(ci, "method") <- method
  attr(ci, "boot.n") <- boot.n
  attr(ci, "boot.stratified") <- boot.stratified
  attr(ci, "vus") <- vus
  ci
}

var.vus <- function(vus, method = c("delong", "bootstrap"),
                    boot.n = 2000, boot.stratified = TRUE,
                    progress = getOption("pROCProgress", interactive()), cl = NULL, ...) {
  vus_stop_if_dots(...)
  mc <- attr(vus, "roc")
  method <- vus_method(if (!missing(method)) method, list(mc))
  if (vus_is_perfect(mc)) {
    warning("var() of a VUS of 1 is always 0 and can be misleading.", call. = FALSE)
  }
  if (method == "delong") {
    return(multiclass_delong_cov(vus_placements(mc)) * vus_scale(mc)^2)
  }
  vuses <- bootstrap.multiclass(list(mc), boot.n, boot.stratified, progress = progress, cl = cl, statistic = vus_resampled)
  var(vuses[1, ]) * vus_scale(mc)^2
}

# The multiclass curves of two VUS, as roc.test and cov compare them: on the
# observations they share if they are paired (see multiclass_two_curves)
vus_two_curves <- function(vus1, vus2, paired, fun) {
  if (!inherits(vus2, "vus")) {
    stop(sprintf("'%s' compares a 'vus' object with another 'vus' object.", fun), call. = FALSE)
  }
  mcs <- multiclass_two_curves(attr(vus1, "roc"), attr(vus2, "roc"), paired)
  roc_utils_pr_warn_percent(mcs[1:2])
  mcs
}

cov.vus <- function(roc1, roc2, method = c("delong", "bootstrap"),
                    boot.n = 2000, boot.stratified = TRUE, boot.return = FALSE,
                    progress = getOption("pROCProgress", interactive()),
                    paired = NULL, cl = NULL, ...) {
  vus_stop_if_dots(...)
  # checked before the pairing, which can build the curves again
  method <- if (!missing(method) && !is.null(method)) match.arg(method)
  mcs <- vus_two_curves(roc1, roc2, paired, "cov")
  method <- vus_method(method, mcs[1:2])
  if (!mcs$paired) {
    return(0)
  }
  if (vus_is_perfect(mcs[[1]]) && vus_is_perfect(mcs[[2]])) {
    warning("cov() of two VUS of 1 is always 0 and can be misleading.", call. = FALSE)
  }
  scales <- c(vus_scale(mcs[[1]]), vus_scale(mcs[[2]]))
  if (method == "delong") {
    return(multiclass_delong_cov(vus_placements(mcs[[1]]), vus_placements(mcs[[2]])) * prod(scales))
  }
  vuses <- bootstrap.multiclass(mcs[1:2], boot.n, boot.stratified, paired = TRUE, progress = progress, cl = cl, statistic = vus_resampled) * scales
  cov <- stats::cov(vuses[1, ], vuses[2, ])
  if (boot.return) {
    attr(cov, "resampled.values") <- vuses
  }
  cov
}

roc.test.vus <- function(roc1, roc2, method = c("delong", "bootstrap"),
                         alternative = c("two.sided", "less", "greater"),
                         paired = NULL, boot.n = 2000, boot.stratified = TRUE,
                         progress = getOption("pROCProgress", interactive()),
                         conf.level = 0.95, cl = NULL, ...) {
  vus_stop_if_dots(...)
  data.names <- roc_test_data_names(substitute(roc1), substitute(roc2))
  alternative <- match.arg(alternative)
  roc_test_check_conf_level(conf.level)
  method <- if (!missing(method) && !is.null(method)) match.arg(method)
  mcs <- vus_two_curves(roc1, roc2, paired, "roc.test")
  method <- vus_method(method, mcs[1:2])
  if (vus_is_perfect(mcs[[1]]) && vus_is_perfect(mcs[[2]])) {
    warning("roc.test() of two VUS of 1 has always p.value = 1 and can be misleading.", call. = FALSE)
  }
  # In fraction, then on the scale of roc1 (as roc.test.aupr)
  scales <- c(vus_scale(mcs[[1]]), vus_scale(mcs[[2]]))
  vuses <- c(vus_tables(mcs[[1]])$vus, vus_tables(mcs[[2]])$vus)
  d <- (vuses[1] - vuses[2]) * scales[1]
  if (method == "delong") {
    # Nakas & Yiannoutsos (2004), eq. 6
    V1 <- vus_placements(mcs[[1]])
    V2 <- vus_placements(mcs[[2]])
    variance <- multiclass_delong_cov(V1) + multiclass_delong_cov(V2) -
      if (mcs$paired) 2 * multiclass_delong_cov(V1, V2) else 0
    sig <- sqrt(variance) * scales[1]
  } else {
    boot.n <- roc_utils_check_boot_n(boot.n)
    replicates <- bootstrap.multiclass(mcs[1:2], boot.n, boot.stratified, paired = mcs$paired, progress = progress, cl = cl, statistic = vus_resampled)
    sig <- sd(replicates[1, ] - replicates[2, ]) * scales[1]
  }
  stat <- roc_test_normal_stat(d, sig)
  htest <- list(
    statistic = stats::setNames(stat, if (method == "delong" && mcs$paired) "Z" else "D"),
    parameter = if (method == "bootstrap") c(boot.n = boot.n, boot.stratified = boot.stratified),
    p.value = roc_test_normal_pvalue(stat, alternative),
    conf.int = roc_test_ci_normal(d, sig, conf.level, alternative),
    estimate = stats::setNames(vuses * scales, c("VUS of roc1", "VUS of roc2")),
    null.value = c("difference in VUS" = 0),
    alternative = alternative,
    method = paste(
      if (method == "delong") "DeLong's" else "Bootstrap", "test for two",
      if (mcs$paired) "correlated" else "", "ROC surfaces"
    ),
    data.names = data.names,
    data.name = data.names,
    roc1 = mcs[[1]],
    roc2 = mcs[[2]]
  )
  htest$method <- gsub("  ", " ", htest$method, fixed = TRUE)
  class(htest) <- "htest"
  htest
}

are.paired.vus <- function(roc1, roc2, ...) {
  vus_stop_if_dots(...)
  inherits(roc2, "vus") && !is.null(multiclass_pair(attr(roc1, "roc"), attr(roc2, "roc")))
}

# The ROC surface of the three classes of 'mc' (Nakas & Yiannoutsos 2004,
# p. 3440): the points (F1(c1), F2(c2) - F2(c1), 1 - F3(c2)) for the ordered
# thresholds c1 <= c2 between the distinct values, as a grid for persp():
# - x: the distinct true class fractions of the first class;
# - y: those of the third class;
# - z: the true class fraction of the second class, the largest over the
#   threshold pairs with these fractions of the first and third class: the
#   optimal classifiers (Waegeman et al. 2008, p. 3). NA without such pair.
# In fraction.
vus_surface <- function(mc) {
  tables <- vus_tables(mc)
  # the cumulative distribution of each class at the thresholds, from below
  # all the values to above them
  F <- sweep(rbind(0, apply(tables$w, 2, cumsum)), 2, tables$totals, "/")
  tcf1 <- F[, 1]
  tcf3 <- 1 - F[, 3]
  x <- sort(unique(tcf1))
  y <- sort(unique(tcf3))
  # the second class gets the most with the lowest c1 and the highest c2
  c1 <- match(x, tcf1)
  c2 <- length(tcf3) + 1 - match(y, rev(tcf3))
  z <- unname(outer(-F[c1, 2], F[c2, 2], "+"))
  z[outer(c1, c2, ">")] <- NA
  list(x = x, y = y, z = z)
}

plot.vus <- function(x, ..., theta = 135, phi = 25, col = NULL, border = NA,
                     xlab = NULL, ylab = NULL, zlab = NULL, zlim = NULL, ticktype = "detailed",
                     identity = TRUE, identity.col = "darkgrey", identity.lty = 1, identity.lwd = 1) {
  mc <- attr(x, "roc")
  if (length(mc$levels) != 3) {
    stop("The ROC surface can only be drawn for three classes.", call. = FALSE)
  }
  surface <- vus_surface(mc)
  scale <- vus_scale(mc)
  label <- function(level) paste0("True class fraction: ", level, if (mc$percent) " (%)")
  if (is.null(col)) {
    # each facet coloured by the mean height of its corners
    z <- surface$z
    corners <- cbind(c(z[-1, -1]), c(z[-1, -ncol(z)]), c(z[-nrow(z), -1]), c(z[-nrow(z), -ncol(z)]))
    col <- hcl.colors(100, "Viridis")[1 + floor(99 * rowMeans(corners, na.rm = TRUE))]
  }
  pmat <- persp(surface$x * scale, surface$y * scale, surface$z * scale, ...,
    theta = theta, phi = phi, col = col, border = border,
    zlim = if (is.null(zlim)) c(0, scale) else zlim, ticktype = ticktype,
    xlab = if (is.null(xlab)) label(mc$levels[1]) else xlab,
    ylab = if (is.null(ylab)) label(mc$levels[3]) else ylab,
    zlab = if (is.null(zlab)) label(mc$levels[2]) else zlab
  )
  if (identity) {
    # the chance plane: the triangle of the corners of the surface
    lines(trans3d(c(1, 0, 0, 1) * scale, c(0, 1, 0, 0) * scale, c(0, 0, 1, 0) * scale, pmat),
      col = identity.col, lty = identity.lty, lwd = identity.lwd
    )
  }
  invisible(pmat)
}
