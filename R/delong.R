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
  nR <- length(roc1$controls)
  mR <- length(roc1$cases)

  nS <- length(roc2$controls)
  mS <- length(roc2$cases)

  VR <- delongPlacements(roc1)
  VS <- delongPlacements(roc2)
  d <- VR$theta - VS$theta

  # A single case or control: the variance is undefined (as in ci_auc_delong)
  if (min(mR, nR, mS, nS) <= 1) {
    return(list("d" = d, "sig" = NA_real_))
  }

  SRX <- sum((VR$X - VR$theta) * (VR$X - VR$theta)) / (mR - 1)
  SSX <- sum((VS$X - VS$theta) * (VS$X - VS$theta)) / (mS - 1)

  SRY <- sum((VR$Y - VR$theta) * (VR$Y - VR$theta)) / (nR - 1)
  SSY <- sum((VS$Y - VS$theta) * (VS$Y - VS$theta)) / (nS - 1)

  SR <- SRX / mR + SRY / nR
  SS <- SSX / mS + SSY / nS

  return(list("d" = d, "sig" = sqrt(SR + SS)))
}

# DeLong's placements count observations: no observation weights
delong_stop_if_weighted <- function(roc) {
  if (!is.null(roc$weights)) {
    stop(roc_utils_no_delong("ROC curves with observation weights"), call. = FALSE)
  }
}

# Weighted curves are refused by ci_auc_roc_method
ci_auc_delong <- function(roc, conf.level, scale, sides) {
  YR <- roc$controls # = C2, n, YRj
  XR <- roc$cases # = C1, m, XRi

  n <- length(YR)
  m <- length(XR)

  # If controls or cases have a single observation, we would produce NaNs in SX and SY
  if (m <= 1 || n <= 1) {
    return(rep(NA, 3))
  }

  V <- delongPlacements(roc)

  SX <- sum((V$X - V$theta) * (V$X - V$theta)) / (m - 1)
  SY <- sum((V$Y - V$theta) * (V$Y - V$theta)) / (n - 1)
  S <- SX / m + SY / n
  roc_utils_auc_ci(V$theta, sqrt(S), conf.level, scale, sides)
}

# pairing: the positions of the observations of each patient in the curves
# (roc_utils_pair)
delong.paired.calculations <- function(roc1, roc2, pairing) {
  calcs <- delong.cov(list(roc1, roc2), factor = FALSE, pairing = pairing)
  L <- c(1, -1)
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
delong.cov <- function(rocs, factor = TRUE, pairing = NULL) {
  V <- lapply(rocs, delongPlacements)
  theta <- vapply(V, `[[`, numeric(1), "theta")
  if (!is.null(pairing) && anyNA(unlist(pairing))) {
    terms <- delong_partial(V, pairing)
    S <- terms$cases$xi * terms$cases$scale / terms$cases$n + terms$controls$xi * terms$controls$scale / terms$controls$n
    absS <- terms$cases$abs.xi * terms$cases$scale / terms$cases$n + terms$controls$abs.xi * terms$controls$scale / terms$controls$n
    return(list(theta = theta, S = S, absS = absS))
  }
  X <- do.call(cbind, lapply(V, `[[`, "X")) # V10, m x k
  Y <- do.call(cbind, lapply(V, `[[`, "Y")) # V01, n x k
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
