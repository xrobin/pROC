# pROC: Tools Receiver operating characteristic (ROC curves) with
# (partial) area under the curve, confidence intervals and comparison.
# Copyright (C) 2010-2014 Xavier Robin, Alexandre Hainard, Natacha Turck,
# Natalia Tiberti, Frédérique Lisacek, Jean-Charles Sanchez,
# Markus Müller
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

# Runs the placements and main calculations for the unpaired DeLong's test.
# The curves are independent, so the variance of the difference is the sum
# of the variances of the two AUCs.
delong.unpaired.calculations <- function(roc1, roc2) {
  # A single case or control: the variance is undefined (as in ci_auc_delong)
  each <- lapply(list(roc1, roc2), function(roc) delong.cov(list(roc), factor = FALSE))
  list("d" = each[[1]]$theta - each[[2]]$theta, "sig" = sqrt(each[[1]]$S[[1, 1]] + each[[2]]$S[[1, 1]]))
}

# DeLong's placements count observations: no observation weights
delong_stop_if_weighted <- function(roc, method = "delong") {
  if (!is.null(roc$weights)) {
    stop(roc_utils_no_delong("ROC curves with observation weights", method), call. = FALSE)
  }
}

# Weighted curves are refused by ci_auc_roc_method
ci_auc_delong <- function(roc, conf.level, scale, sides) {
  calcs <- delong.cov(list(roc), factor = FALSE)
  # A single case or control: the variance is undefined
  if (is.na(calcs$S[[1, 1]])) {
    return(rep(NA, 3))
  }
  roc_utils_auc_ci(calcs$theta, sqrt(calcs$S[[1, 1]]), conf.level, scale, sides)
}

# The CI of the AUC with its unbiased variance (delong_unbiased_cov).
# Weighted curves are refused by ci_auc_roc_method.
ci_auc_unbiased <- function(roc, conf.level, scale, sides) {
  calcs <- delong_unbiased_cov(list(roc))
  if (is.na(calcs$S[[1, 1]])) {
    return(rep(NA, 3))
  }
  roc_utils_auc_ci(calcs$theta, sqrt(calcs$S[[1, 1]]), conf.level, scale, sides)
}

# pairing: the positions of the observations of each patient in the curves
# (roc_utils_pair)
delong.paired.calculations <- function(roc1, roc2, pairing) {
  clustered <- !is.null(roc1$cluster)
  calcs <- delong.cov(list(roc1, roc2), factor = clustered, pairing = pairing)
  L <- c(1, -1)
  if (clustered) {
    # The sums over the clusters can be equal although the placements are not:
    # the factor W gives the variance without cancellation
    tested <- roc_test_contrasts(t(L), calcs$theta, calcs$W, calcs$absW)
    return(list("d" = tested$d, "sig" = tested$sd))
  }
  # A single case or control: cov() and thus sig are NA (as in ci_auc_delong)
  variance <- drop(L %*% calcs$S %*% L)
  # (the covariance of partially paired curves can exceed the variances)
  list("d" = sum(L * calcs$theta), "sig" = if (is.na(variance) || variance >= 0) sqrt(variance) else NaN)
}

# AUCs (theta) of k paired ROC curves and their covariance matrix S,
# DeLong et al. (1988) p. 840: S = S10 / m + S01 / n.
# With factor = TRUE, also W, a factor of S (S = W'W): the centred placements
# of each observation, and absW, the size of the placements before centring.
# With 'pairing' (the positions of the observations of each patient in the
# curves, roc_utils_pair), the curves can lack some patients (partially
# paired): S is that of Zhou and Gatsonis (1996), p. 1690 (delong_partial),
# the same as above if the curves hold the same patients (computed as
# above: every patient in every curve holds the same position). No factor
# W, but
# absS, S computed from the placements before centring and in absolute
# value: the size of the terms that S is the difference of.
# Clustered curves (clustered_roc) have the covariance matrix of Obuchowski
# (1997): delong_clustered_cov.
delong.cov <- function(rocs, factor = TRUE, pairing = NULL) {
  V <- lapply(rocs, delongPlacements)
  theta <- vapply(V, `[[`, numeric(1), "theta")
  clustered <- !is.null(rocs[[1]]$cluster)
  if (!is.null(pairing) && anyNA(unlist(pairing))) {
    if (clustered) {
      stop(roc_utils_no_delong("partially paired clustered ROC curves"), call. = FALSE)
    }
    terms <- delong_partial(V, pairing)
    S <- terms$cases$xi * terms$cases$scale / terms$cases$n + terms$controls$xi * terms$controls$scale / terms$controls$n
    absS <- terms$cases$abs.xi * terms$cases$scale / terms$cases$n + terms$controls$abs.xi * terms$controls$scale / terms$controls$n
    return(list(theta = theta, S = S, absS = absS))
  }
  X <- do.call(cbind, lapply(V, `[[`, "X")) # V10, m x k
  Y <- do.call(cbind, lapply(V, `[[`, "Y")) # V01, n x k
  if (clustered) {
    return(delong_clustered_cov(theta, X, Y, roc_utils_cluster_ids(rocs[[1]])))
  }
  calcs <- list(
    theta = theta,
    S = stats::cov(X) / nrow(X) + stats::cov(Y) / nrow(Y)
  )
  if (factor) {
    calcs$W <- rbind(roc_utils_cov_factor(X) / sqrt(nrow(X)), roc_utils_cov_factor(Y) / sqrt(nrow(Y)))
    calcs$absW <- rbind(roc_utils_cov_factor(X, centre = FALSE) / sqrt(nrow(X)), roc_utils_cov_factor(Y, centre = FALSE) / sqrt(nrow(Y)))
  }
  calcs
}

# delong.cov for clustered curves of the same observations: the covariance
# matrix of Obuchowski (1997), Eqs. 4 and 5 (p. 570), from the placements of
# the cases X and of the controls Y and the clusters of these observations
# 'ids' (roc_utils_cluster_ids). With A and B the sums over each cluster (in
# rows) of the centred placements of its cases and of its controls, divided by
# the numbers M of cases and N of controls, and c10, c01 and c11 the factors
# I / (I - 1) of the clusters with cases, with controls, and of all of them,
#   S = S10 / M + S01 / N + (S11 + S11') / (M N)
#     = c10 A'A + c01 B'B + c11 (A'B + B'A)
#     = c11 (A + B)'(A + B) + (c10 - c11) A'A + (c01 - c11) B'B
# which gives the factor W (c11 is the smallest of the three). Fewer than two
# clusters with cases, or with controls: NA, as with a single observation.
delong_clustered_cov <- function(theta, X, Y, ids) {
  sums <- function(x, cluster) {
    # (a row for each cluster, in the same order)
    sums <- rowsum(rbind(x, matrix(0, ids$n, ncol(x))), c(cluster, seq_len(ids$n)))
    rownames(sums) <- NULL
    sums / nrow(x)
  }
  inflation <- function(clusters) {
    n <- length(unique(clusters))
    if (n > 1) n / (n - 1) else NA_real_
  }
  c10 <- inflation(ids$cases)
  c01 <- inflation(ids$controls)
  c11 <- inflation(c(ids$cases, ids$controls))
  factor.of <- function(X, Y) {
    A <- sums(X, ids$cases)
    B <- sums(Y, ids$controls)
    rbind(sqrt(c11) * (A + B), sqrt(c10 - c11) * A, sqrt(c01 - c11) * B)
  }
  centred <- function(x) sweep(x, 2, theta)
  W <- factor.of(centred(X), centred(Y))
  list(theta = theta, S = crossprod(W), W = W, absW = factor.of(X, Y))
}

# The unbiased covariance matrix S of the AUCs (theta) of k empirical curves
# of the same patients (Tcheuko, Gallas and Samuelson (2016), Eq. 7 (p. 90)
# and Corollary 6.1 (p. 91)): DeLong's minus the residual mean square of the
# two-way layout of the kernels divided by nm, by which DeLong's is biased
# high (sect. 6, p. 92). With absS, the size of the terms S is the
# difference of (roc_test_contrasts). A single case or control: NA (as
# delong.cov).
delong_unbiased_cov <- function(rocs) {
  for (roc in rocs) {
    delong_stop_if_weighted(roc, "unbiased")
    roc_utils_stop_if_clustered(roc, "The unbiased method")
  }
  calcs <- delong.cov(rocs)
  n <- length(rocs[[1]]$controls)
  m <- length(rocs[[1]]$cases)
  correction <- if (n > 1 && m > 1) {
    delong_residual_ss(rocs) / ((n - 1) * (m - 1)) / (n * m)
  } else {
    NA_real_
  }
  list(theta = calcs$theta, S = calcs$S - correction, absS = crossprod(calcs$absW) + abs(correction))
}

# The difference d of the AUCs of two curves and its standard deviation sig,
# with the unbiased variances (delong_unbiased_cov) of two independent
# curves or of two paired ones
delong_unbiased_calculations <- function(roc1, roc2, paired) {
  if (paired) {
    calcs <- delong_unbiased_cov(list(roc1, roc2))
    L <- c(1, -1)
    variance <- drop(L %*% calcs$S %*% L)
    theta <- calcs$theta
  } else {
    each <- list(delong_unbiased_cov(list(roc1)), delong_unbiased_cov(list(roc2)))
    variance <- each[[1]]$S[[1, 1]] + each[[2]]$S[[1, 1]]
    theta <- c(each[[1]]$theta, each[[2]]$theta)
  }
  # (the unbiased variance of a difference can be below zero)
  list(d = theta[[1]] - theta[[2]], sig = if (is.na(variance) || variance >= 0) sqrt(variance) else NaN)
}

# Tcheuko et al. (2016) treat curves of the same patients only
delong_stop_if_partially_paired <- function(pairing) {
  if (!is.null(pairing) && anyNA(unlist(pairing))) {
    stop(roc_utils_no_delong("partially paired ROC curves", "unbiased"), call. = FALSE)
  }
}

# The residual sums of squares and cross products SSe (Table 1 of Tcheuko
# et al. (2016), p. 90) of the kernels of k curves of the same patients:
# 1 for a case ranked above a control, 1/2 for a tie, 0 otherwise. On twice
# the kernels, integer counts: exact.
delong_residual_ss <- function(rocs) {
  oriented <- function(which) {
    vapply(rocs, function(roc) {
      x <- as.numeric(roc[[which]])
      if (roc$direction == ">") -x else x
    }, numeric(length(rocs[[1]][[which]])))
  }
  # Each observation of the smaller class against all those of the other:
  # one column per curve. The formula is symmetric in the two classes.
  outer.class <- oriented("cases")
  inner.class <- oriented("controls")
  orientation <- 1
  if (nrow(outer.class) > nrow(inner.class)) {
    swapped <- outer.class
    outer.class <- inner.class
    inner.class <- swapped
    orientation <- -1
  }
  outer.class <- matrix(outer.class, ncol = length(rocs))
  inner.class <- matrix(inner.class, ncol = length(rocs))
  n.outer <- nrow(outer.class)
  n.inner <- nrow(inner.class)
  products <- matrix(0, length(rocs), length(rocs))
  inner.sums <- matrix(0, n.inner, length(rocs))
  outer.sums <- matrix(0, n.outer, length(rocs))
  for (i in seq_len(n.outer)) {
    kernels <- sign(orientation * (rep(outer.class[i, ], each = n.inner) - inner.class)) + 1
    products <- products + crossprod(kernels)
    inner.sums <- inner.sums + kernels
    outer.sums[i, ] <- colSums(kernels)
  }
  total <- colSums(outer.sums)
  (n.outer * n.inner * products - n.inner * crossprod(inner.sums) - n.outer * crossprod(outer.sums) + tcrossprod(total)) /
    (4 * n.outer * n.inner)
}

# The terms of the covariance matrix of Zhou and Gatsonis (1996), p. 1690,
# of partially paired curves with placements V (delongPlacements) and the
# positions of the observations of each patient in them 'pairing'
# (roc_utils_pair): S_kl = m_kl / (m_k m_l) xi10 + n_kl / (n_k n_l) xi01,
# with m_kl the cases in both curves k and l (m_2 in the paper; m_kk = m_k,
# the cases of curve k), xi10 the sum over them of the products of their
# placements centred on the AUCs, divided by m_kl - 1 (and n_kl, xi01 for
# the controls). For the cases and for the controls: xi, the number n of
# patients and scale = n m_kl / (m_k m_l), so that the term of S is
# xi * scale / n, and abs.xi, xi of the placements before centring and in
# absolute value.
delong_partial <- function(V, pairing) {
  term <- function(placements, positions) {
    E <- absE <- matrix(0, nrow(positions), ncol(positions))
    for (k in seq_along(V)) {
      present <- !is.na(positions[, k])
      placed <- V[[k]][[placements]][positions[present, k]]
      E[present, k] <- placed - V[[k]]$theta
      absE[present, k] <- abs(placed)
    }
    shared <- crossprod(!is.na(positions) * 1)
    # A single shared observation: no covariance. None: no term.
    xi <- function(E) {
      xi <- crossprod(E) / (shared - 1)
      xi[shared == 1] <- NA
      xi[shared == 0] <- 0
      xi
    }
    list(xi = xi(E), abs.xi = xi(absE), n = nrow(positions), scale = nrow(positions) * shared / tcrossprod(diag(shared)))
  }
  list(cases = term("X", pairing$cases), controls = term("Y", pairing$controls))
}

delongPlacements <- function(roc) {
  delong_stop_if_weighted(roc)
  if (roc_utils_is_ordered_roc(roc)) {
    roc$cases <- as.numeric(roc$cases)
    roc$controls <- as.numeric(roc$controls)
  }
  placements <- delongPlacementsCpp(roc)

  auc <- roc$auc / ifelse(roc$percent, 100, 1)
  if (!isTRUE(all.equal(placements$theta, auc, tolerance = tolerance_delong_theta))) {
    roc_utils_bug(sprintf("error in calculating DeLong's theta: got %.20f instead of %.20f", placements$theta, auc), roc = roc, placements = placements)
  }

  return(placements)
}
