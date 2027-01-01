# pROC: Tools Receiver operating characteristic (ROC curves) with
# (partial) area under the curve, confidence intervals and comparison.
# Copyright (C) 2011-2014 Xavier Robin, Alexandre Hainard, Natacha Turck,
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

# Formula 3 from Obuchowski 2004, p. 1123
# Variance of an AUC given kappa
var_theta_obuchowski <- function(theta, kappa) {
  A <- qnorm(theta) * 1.414
  (0.0099 * exp(-A^2 / 2)) * ((5 * A^2 + 8) + (A^2 + 8) / kappa)
}

# Formulas from Obuchowski 1997, table 1 p. 1531
expr1 <- function(A, B) {
  exp(-A^2 / (2 * (1 + B^2)))
}
expr2 <- function(B) {
  1 + B^2
}
expr3 <- function(cdagger1, cdagger2) {
  pnorm(cdagger1) - pnorm(cdagger2)
}
expr4 <- function(cddagger1, cddagger2) {
  exp(-cddagger1) - exp(-cddagger2)
}

cdagger <- function(A, B, FPRi) {
  (qnorm(FPRi) + A * B * (1 + B^2)^(-1)) * (1 + B^2)^(1 / 2)
}

cddagger <- function(cdagger) {
  cdagger^2 / 2
}

f.full <- function(A, B) {
  expr1 <- expr1(A, B)
  expr2 <- expr2(B)
  expr1 * (2 * pi * expr2)^(-1 / 2)
}

# The partial-area functions take the FPR bounds of the partial area in the
# order (upper, lower): FPR1 is the upper bound and FPR2 the lower bound. With
# this order, expr3 and -expr4 are the paper's expr 3 and expr 4 (Table I,
# p. 1531), and f and g are the published derivatives of Equation 1.
f.partial <- function(A, B, FPR1, FPR2) {
  cdagger1 <- cdagger(A, B, FPR1)
  cdagger2 <- cdagger(A, B, FPR2)
  expr1 <- expr1(A, B)
  expr2 <- expr2(B)
  expr3 <- expr3(cdagger1, cdagger2)
  expr1 * (2 * pi * expr2)^(-1 / 2) * expr3
}

g.full <- function(A, B) {
  expr1 <- expr1(A, B)
  expr2 <- expr2(B)
  -expr1 * A * B * (2 * pi * expr2^3)^(-1 / 2)
}

g.partial <- function(A, B, FPR1, FPR2) {
  cdagger1 <- cdagger(A, B, FPR1)
  cdagger2 <- cdagger(A, B, FPR2)
  cddagger1 <- cddagger(cdagger1)
  cddagger2 <- cddagger(cdagger2)
  expr1 <- expr1(A, B)
  expr2 <- expr2(B)
  expr3 <- expr3(cdagger1, cdagger2)
  expr4 <- expr4(cddagger1, cddagger2)
  # -expr4 is the paper's expr 4 with FPR1 the upper bound (see f.partial)
  expr1 * (2 * pi * expr2)^(-1) * (-expr4) - A * B * expr1 * (2 * pi * expr2^3)^(-1 / 2) * expr3
}

# Binormal A and B parameters of Obuchowski & McClish (1997), with
# qnorm(TPR) = A + B * qnorm(FPR): their maximum-likelihood estimates (O&M
# p. 1531), those of method = "binormal" smoothing.
binormal_params_obuchowski <- function(roc) {
  fit <- smooth(roc, method = "binormal")$binormal
  c(A = fit$a, B = fit$b)
}

# Variance of a ROC curve given a 'roc' object
# kappa: ratio of controls to cases (defaults to the observed one)
var_roc_obuchowski <- function(roc, kappa = length(roc$controls) / length(roc$cases)) {
  params <- binormal_params_obuchowski(roc)
  A <- params[["A"]]
  B <- params[["B"]]

  if (!identical(attr(roc$auc, "partial.auc"), FALSE)) {
    FPR1 <- 1 - attr(roc$auc, "partial.auc")[2]
    FPR2 <- 1 - attr(roc$auc, "partial.auc")[1]
    va <- var_params_obuchowski(A, B, kappa, FPR1, FPR2)
  } else {
    va <- var_params_obuchowski(A, B, kappa)
  }
  return(va * mcclish_slope_obuchowski(roc)^2)
}

# Slope of the McClish (1989) correction of the partial AUC of a 'roc' object
# in fraction: (1 + (auc - min) / (max - min)) / 2 has slope 1 / (2 * (max - min)).
# 1 when the AUC is not corrected.
mcclish_slope_obuchowski <- function(roc) {
  if (!isTRUE(attr(roc$auc, "partial.auc.correct"))) {
    return(1)
  }
  partial.auc <- attr(roc$auc, "partial.auc")
  1 / (2 * (roc_utils_max_partial_auc(partial.auc, FALSE) - roc_utils_min_partial_auc(partial.auc, FALSE)))
}

# Variance of a ROC curve given the parameters
# Obuchowski 1997, formula 4 p. 1530
# A and B: params of the binormal ROC curve
# kappa: proportion controls / cases
# FPR1, FPR2: the upper (1) and lower (2) FPR bounds of the pAUC interval
var_params_obuchowski <- function(A, B, kappa, FPR1, FPR2) {
  if (!missing(FPR1) && !is.null(FPR1) && !missing(FPR1) && !is.null(FPR2)) {
    f.partial(A, B, FPR1, FPR2)^2 * (1 + B^2 / kappa + A^2 / 2) + g.partial(A, B, FPR1, FPR2)^2 * B^2 * (1 + kappa) / (2 * kappa)
  } else {
    f.full(A, B)^2 * (1 + B^2 / kappa + A^2 / 2) + g.full(A, B)^2 * B^2 * (1 + kappa) / (2 * kappa)
  }
}

# Correlations r_N (controls) and r_A (cases) of Equation 5, "the
# correlations of the underlying bivariate normal distributions" (Obuchowski
# and McClish, 1997, p. 1539; they give no estimator): those of the bivariate
# binormal fit to the two curves (binormal_paired_fit; Metz, Herman and Roe,
# 1998), whose controls and cases are paired in the same order. The
# correlation of the predictor values is not used: a monotone transformation
# of a predictor changes it, and leaves the curves as they are.
cor_obuchowski <- function(roc1, roc2) {
  fits <- lapply(list(roc1, roc2), function(roc) smooth(roc, method = "binormal")$binormal)
  pairing <- lapply(list(controls = roc1$controls, cases = roc1$cases), function(x) cbind(seq_along(x), seq_along(x)))
  binormal_paired_fit(roc1, roc2, fits[[1]], fits[[2]], pairing, warn = FALSE)$rho
}

# Covariance of 2 given 'roc' objects (under the alternative hypothesis)
# kappa: ratio of controls to cases (defaults to the observed one)
cov_roc_obuchowski <- function(roc1, roc2, kappa = length(roc1$controls) / length(roc1$cases)) {
  params1 <- binormal_params_obuchowski(roc1)
  A1 <- params1[["A"]]
  B1 <- params1[["B"]]
  params2 <- binormal_params_obuchowski(roc2)
  A2 <- params2[["A"]]
  B2 <- params2[["B"]]
  rho <- cor_obuchowski(roc1, roc2)
  ra <- rho[["cases"]]
  rn <- rho[["controls"]]
  if (has.partial.auc(roc1$auc) != has.partial.auc(roc2$auc)) {
    stop("Obuchowski method is not supported between a full and a partial AUC.")
  }
  if (!identical(attr(roc1$auc, "partial.auc"), FALSE)) {
    FPR11 <- 1 - attr(roc1$auc, "partial.auc")[2]
    FPR12 <- 1 - attr(roc1$auc, "partial.auc")[1]
    FPR21 <- 1 - attr(roc2$auc, "partial.auc")[2]
    FPR22 <- 1 - attr(roc2$auc, "partial.auc")[1]
    co <- cov_params_obuchowski(A1, B1, A2, B2, rn, ra, kappa, FPR11, FPR12, FPR21, FPR22)
  } else {
    co <- cov_params_obuchowski(A1, B1, A2, B2, rn, ra, kappa)
  }
  return(co * mcclish_slope_obuchowski(roc1) * mcclish_slope_obuchowski(roc2))
}

# Covariance under the null hypothesis
# roc1 is taken as null: both curves have the binormal parameters of roc1
# (Obuchowski's DESIGNROC program, "A and B under the null hypothesis")
# kappa: ratio of controls to cases (defaults to the observed one)
cov0.roc.obuchowski <- function(roc1, roc2, kappa = length(roc1$controls) / length(roc1$cases)) {
  params <- binormal_params_obuchowski(roc1)
  A <- params[["A"]]
  B <- params[["B"]]
  rho <- cor_obuchowski(roc1, roc2)
  ra <- rho[["cases"]]
  rn <- rho[["controls"]]
  stop_if_different_fpr_obuchowski(roc1, roc2)
  if (!identical(attr(roc1$auc, "partial.auc"), FALSE)) {
    FPR1 <- 1 - attr(roc1$auc, "partial.auc")[2]
    FPR2 <- 1 - attr(roc1$auc, "partial.auc")[1]
    co <- cov_params_obuchowski(A, B, A, B, rn, ra, kappa, FPR1, FPR2, FPR1, FPR2)
  } else {
    co <- cov_params_obuchowski(A, B, A, B, rn, ra, kappa)
  }
  return(co)
}

# The null hypothesis (both curves with the parameters of roc1) is defined
# for one FPR range only
stop_if_different_fpr_obuchowski <- function(roc1, roc2) {
  if (!identical(attr(roc1$auc, "partial.auc"), attr(roc2$auc, "partial.auc"))) {
    stop("The FPR ranges of the two ROC curves must be identical.")
  }
}

# Covariance of a ROC curve given the parameters
# Obuchowski 1997, formula 5 p. 1531
# (A|B)(1|2): A and B params of the binormal ROC curve
# rn, ra: correlation of the results in ROC curves 1 and 2 in controls (n) and cases (a) patients
# kappa: proportion controls / cases
# FPR(1|2)(1|2): the bounds of the pAUC interval:
#    ***** ROC curve 1 or 2
#         ***** upper (1) or lower (2) FPR bound of the interval
cov_params_obuchowski <- function(A1, B1, A2, B2, rn, ra, kappa, FPR11, FPR12, FPR21, FPR22) {
  if (!missing(FPR11) && !is.null(FPR11) &&
    !missing(FPR12) && !is.null(FPR12) &&
    !missing(FPR21) && !is.null(FPR21) &&
    !missing(FPR22) && !is.null(FPR22)) {
    f1 <- f.partial(A1, B1, FPR11, FPR12)
    f2 <- f.partial(A2, B2, FPR21, FPR22)
    g1 <- g.partial(A1, B1, FPR11, FPR12)
    g2 <- g.partial(A2, B2, FPR21, FPR22)
  } else {
    f1 <- f.full(A1, B1)
    f2 <- f.full(A2, B2)
    g1 <- g.full(A1, B1)
    g2 <- g.full(A2, B2)
  }
  f1 * f2 * (ra + rn * B1 * B2 / kappa + ra^2 * A1 * A2 / 2) +
    g1 * g2 * (B1 * B2 * (rn^2 + kappa * ra^2) / (2 * kappa)) +
    f1 * g2 * (ra^2 * A1 * B2 / 2) + f2 * g1 * (ra^2 * A2 * B1 / 2)
}
