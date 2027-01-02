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

# Maximum-likelihood fit of the conventional binormal model, Dorfman DD,
# Alf E (1969) J Math Psychol 6:487-496 (D&A), to the categories of the
# curve (as for the proper fit), started from the least-squares line on
# normal-deviate axes (MH&S p. 1034). References:
# - G&M: Grey DR, Morgan BJT (1972) J Math Psychol 9:128-139, who correct
#   the expected information of D&A (p. 132);
# - MH&S: Metz CE, Herman BA, Shen J-H (1998) Stat Med 17:1033-1053.
smooth_roc_binormal <- function(roc, n) {
  categories <- binormal_categories(roc)
  # A single point (two categories) gives two rates for three parameters
  # (a, b and its cut-point): a family of binormal curves passes through
  # it. Degenerate data have no finite a and b (binormal_degenerate).
  if (length(categories$controls) < 3) {
    stop("ROC curve not smoothable (not enough points).")
  }
  if (binormal_degenerate(categories$controls, categories$cases)) {
    stop("ROC curve not smoothable (degenerate data).")
  }
  # From the counts, so that a curve in percent has exactly the same fit
  fraction <- function(rate, n) round(rate * ifelse(roc$percent, 1 / 100, 1) * n) / n
  df <- data.frame(
    sp = qnorm(fraction(roc$specificities, length(roc$controls))),
    se = qnorm(fraction(roc$sensitivities, length(roc$cases)))
  )
  df <- df[is.finite(df$sp) & is.finite(df$se), ]
  # Empty levels of ordered predictors give the same ROC point several times,
  # next to each other in curve order: count each point once in the fit
  df <- df[c(TRUE, diff(df$sp) != 0 | diff(df$se) != 0), ]
  # The points inside the unit square can have no least-squares line while
  # those on its borders make the data non-degenerate: the fit then starts
  # from a = b = 1 (not from a source)
  start <- if (binormal_no_ls(df)) c(a = 1, b = 1) else binormal_ls(df)
  fit <- binormal_fit(categories$controls, categories$cases, start)
  if (!fit$converged) {
    stop("ROC curve not smoothable (the binormal fit did not converge).")
  }
  # qnorm(TPF) = a + b * qnorm(FPF), with qnorm(FPF) = -qnorm(sp)
  se <- qnorm(seq(0, 1, 1 / (n - 1)))
  sp <- (fit$a - se) / fit$b

  return(list(
    sensitivities = pnorm(se) * ifelse(roc$percent, 100, 1),
    specificities = pnorm(sp) * ifelse(roc$percent, 100, 1),
    binormal = list(
      a = fit$a, b = fit$b, cutpoints = fit$cutpoints, logLik = fit$logLik,
      categories = data.frame(controls = categories$controls, cases = categories$cases),
      # the category and the cluster of each observation, for binormal_influence()
      clusters = if (!is.null(roc$cluster)) c(roc_utils_cluster_ids(roc), list(category = categories$category))
    )
  ))
}

# The least-squares line through the points on normal-deviate axes,
# qnorm(sp) = c0 + c1 * qnorm(se): as qnorm(FPF) = -qnorm(sp), its a and b
# in qnorm(TPF) = a + b * qnorm(FPF) are a = -c0 / c1 and b = -1 / c1.
# The points of a ROC curve go down, so b > 0 if they have such a line
# (binormal_no_ls).
# tol = 0: the slope of sensitivities that differ by less than the rank
# tolerance of lm() is estimated, not dropped (NA).
binormal_ls <- function(df) {
  co <- unname(coefficients(lm(sp ~ se, df, tol = 0)))
  c(a = -co[1] / co[2], b = -1 / co[2])
}

# Integral of Phi(a + b z) dPhi(z) for z between z[1] <= z[2]: the area
# under the binormal curve ROC(e) = Phi(a + b qnorm(e)) between the FPF
# pnorm(z), by numerical integration (McClish 1989, p. 191, Eq. 3' with the
# bounds of Eq. 4).
# integrate() needs a smooth integrand that it cannot miss:
# - a steep curve (b > 1) is integrated by parts, along a + b z;
# - the integral is split at 0, the mode of dnorm;
# - beyond |z| = 39 dnorm vanishes in double precision: the bound is
#   infinite.
binormal_area <- function(a, b, z) {
  if (b > 1) {
    u <- a + b * z
    return(diff(pnorm(u) * pnorm(z)) - binormal_area(-a / b, 1 / b, u))
  }
  z[abs(z) > 39] <- sign(z[abs(z) > 39]) * Inf
  z <- unique(c(z[1], if (z[1] < 0 && z[2] > 0) 0, z[2]))
  area <- 0
  for (i in seq_along(z)[-1]) {
    area <- area + integrate(function(z) pnorm(a + b * z) * dnorm(z), z[i - 1], z[i], rel.tol = tolerance_integrate, abs.tol = 0)$value
  }
  area
}

# Partial AUC of the binormal curve between the specificities or
# sensitivities partial.auc (decreasing). The curve gives the specificity
# from the sensitivity as pnorm(a / b + qnorm(1 - se) / b): the sensitivity
# focus is the same area with a / b and 1 / b.
binormal_partial_auc <- function(a, b, partial.auc, focus) {
  if (focus == "sensitivity") {
    a <- a / b
    b <- 1 / b
  }
  binormal_area(a, b, qnorm(partial.auc, lower.tail = FALSE))
}

# Probabilities of the categories between the cut-points z (D&A Eqs. 1-2):
# F(Z_j) - F(Z_j-1) for the controls, F(b Z_j - a) - F(b Z_j-1 - a) for
# the cases, with Z_0 = -Inf and Z_I = Inf
binormal_probs <- function(a, b, z) {
  list(
    controls = binormal_pdiff(-c(-Inf, z, Inf)),
    cases = binormal_pdiff(-c(-Inf, b * z - a, Inf))
  )
}

# Maximum of the log-likelihood (D&A Eq. 3: sum of r_ij log P_ij) over a,
# b and the cut-points, from start = c(a, b), by the method of scoring
# that D&A use (p. 490, Eq. 7), finished with Newton steps
# (binormal_scoring)
binormal_fit <- function(k, l, start) {
  I <- length(k)
  a <- start[["a"]]
  b <- start[["b"]]
  # Initial cut-points: the ML estimate of each one given a and b (MH&S
  # p. 1039, Eq. 14). (D&A p. 490 take the controls' cumulative
  # proportions, which the runs of cases would leave tied, "and
  # consequently the matrix {a_ij} will have infinite terms", G&M p. 133.)
  z <- binormal_start_cutpoints(cumsum(k)[-I], cumsum(l)[-I], a, b, sum(k), sum(l))
  binormal_scoring(c(a, b, z), k, l)
}

# The cut-points t that maximize the likelihood of each dichotomy of the
# categories given a and b: the roots of MH&S Eq. 14, with k.below and
# l.below the controls and cases below each one (MH&S Eq. 15). The
# controls' term alone has its root at qnorm(k.below / n.controls), the
# cases' term at (qnorm(l.below / n.cases) + a) / b, and both decrease with
# t: the root is between the two, and increases with k.below and l.below.
binormal_start_cutpoints <- function(k.below, l.below, a, b, n.controls, n.cases) {
  binormalStartCutpointsCpp(k.below, l.below, a, b, n.controls, n.cases)
}

# Log-likelihood (D&A Eq. 3) at theta = c(a, b, cut-points); -Inf outside
# the parameter space (b <= 0 or cut-points not increasing)
binormal_loglik <- function(theta, k, l) {
  z <- theta[-(1:2)]
  if (theta[2] <= 0 || any(diff(z) <= 0)) {
    return(-Inf)
  }
  p <- binormal_probs(theta[1], theta[2], z)
  sum(k[k > 0] * log(p$controls[k > 0])) + sum(l[l > 0] * log(p$cases[l > 0]))
}

# Score (D&A Eqs. 4-6) and information at theta = c(a, b, cut-points).
# With observed = FALSE, the information is D&A's A, minus the expected
# second derivatives (p. 490): for each multinomial, the sum over the
# categories of n p' p'^T / p, with p' the derivatives of a category's
# probability. Its elements are those of G&M (pp. 132-133, Eq. 4), not
# those printed by D&A (p. 490), which "contain errors" (G&M p. 132): the
# terms in b and a cut-point lack the cut-points, and those of two
# neighbouring cut-points are not 0. With observed = TRUE, it is minus the
# second derivatives of the log-likelihood: the sum of
# r (p' p'^T / p^2 - p'' / p). Category j depends on the cut-points j - 1
# (lo) and j (hi) only, so both are tridiagonal in the cut-points, bordered
# by the rows of a and b: they are returned as the diagonal and
# off-diagonal in the cut-points (t.diag, t.off), the cut-points x (a, b)
# border, and the (a, b) block.
binormal_derivatives <- function(theta, k, l, observed = FALSE) {
  I <- length(k)
  a <- theta[1]
  b <- theta[2]
  z <- theta[-(1:2)]
  p <- binormal_probs(a, b, z)
  # values at the cut-points below (lo) and above (hi) each category; 0
  # beyond the ends
  phi <- c(0, dnorm(z), 0)
  f <- c(0, dnorm(b * z - a), 0)
  f1 <- -c(0, b * z - a, 0) * f # derivative of dnorm at b z - a
  zz <- c(0, z, 0)
  lo <- 1:I
  hi <- 2:(I + 1)
  zero <- numeric(I)
  # first (d) and second (dd) derivatives of each category's probability:
  # controls F(Z_j) - F(Z_j-1) (D&A Eq. 1), cases F(b Z_j - a) - F(b Z_j-1 - a)
  # (D&A Eq. 2)
  groups <- list(
    list(
      r = k, p = p$controls, n = sum(k),
      d = list(a = zero, b = zero, lo = -phi[lo], hi = phi[hi]),
      dd = list(aa = zero, ab = zero, alo = zero, ahi = zero, bb = zero, blo = zero, bhi = zero, lolo = zz[lo] * phi[lo], hihi = -zz[hi] * phi[hi])
    ),
    list(
      r = l, p = p$cases, n = sum(l),
      d = list(a = f[lo] - f[hi], b = f[hi] * zz[hi] - f[lo] * zz[lo], lo = -b * f[lo], hi = b * f[hi]),
      dd = list(
        aa = f1[hi] - f1[lo], ab = f1[lo] * zz[lo] - f1[hi] * zz[hi], alo = b * f1[lo], ahi = -b * f1[hi],
        bb = f1[hi] * zz[hi]^2 - f1[lo] * zz[lo]^2, blo = -(b * f1[lo] * zz[lo] + f[lo]), bhi = b * f1[hi] * zz[hi] + f[hi],
        lolo = -b^2 * f1[lo], hihi = b^2 * f1[hi]
      )
    )
  )
  score <- numeric(I + 1)
  t.diag <- numeric(I - 1)
  t.off <- numeric(I - 2)
  border <- matrix(0, I - 1, 2)
  ab <- matrix(0, 2, 2)
  for (g in groups) {
    s <- ifelse(g$r > 0, g$r / g$p, 0)
    score <- score + c(sum(s * g$d$a), sum(s * g$d$b), (s * g$d$hi)[-I] + (s * g$d$lo)[-1])
    # information of each category between two parameters x and y
    if (observed) {
      w <- ifelse(g$r > 0, g$r / g$p^2, 0)
      info <- function(x, y, xy) w * g$d[[x]] * g$d[[y]] - s * if (is.null(xy)) 0 else g$dd[[xy]]
    } else {
      # d / p first: n / p overflows for a tiny p
      info <- function(x, y, xy) g$n * ifelse(g$p > 0, g$d[[x]] / g$p, 0) * g$d[[y]]
    }
    t.diag <- t.diag + info("hi", "hi", "hihi")[-I] + info("lo", "lo", "lolo")[-1]
    t.off <- t.off + info("lo", "hi", NULL)[-c(1, I)]
    border <- border + cbind(
      info("a", "hi", "ahi")[-I] + info("a", "lo", "alo")[-1],
      info("b", "hi", "bhi")[-I] + info("b", "lo", "blo")[-1]
    )
    ab.ab <- sum(info("a", "b", "ab"))
    ab <- ab + matrix(c(sum(info("a", "a", "aa")), ab.ab, ab.ab, sum(info("b", "b", "bb"))), 2)
  }
  list(score = score, t.diag = t.diag, t.off = t.off, border = border, ab = ab)
}

# Solve the tridiagonal system T x = y (T symmetric, as diagonal and
# off-diagonal) for each column of y, by Gaussian elimination without
# pivoting: T is positive definite
binormal_tridiagonal_solve <- function(t.diag, t.off, y) {
  binormalTridiagonalSolveCpp(t.diag, t.off, as.matrix(y))
}

# The tridiagonal block T of the information d (binormal_derivatives)
# solved for y and for the border, and the Schur complement of T, in O(I)
binormal_schur <- function(d, y = NULL) {
  solved <- binormal_tridiagonal_solve(d$t.diag, d$t.off, cbind(d$border, y))
  border <- solved[, 1:2, drop = FALSE]
  list(y = solved[, -(1:2)], border = border, complement = d$ab - crossprod(d$border, border))
}

# The step information^-1 score at theta, solved through the tridiagonal
# block of the information (Schur complement), in O(I); NULL if it fails
binormal_step <- function(theta, k, l, observed) {
  d <- binormal_derivatives(theta, k, l, observed)
  schur <- binormal_schur(d, d$score[-(1:2)])
  step.ab <- tryCatch(solve(schur$complement, d$score[1:2] - crossprod(d$border, schur$y)), error = function(e) NULL)
  if (is.null(step.ab)) {
    return(NULL)
  }
  step <- c(step.ab, schur$y - schur$border %*% step.ab)
  if (!all(is.finite(step))) {
    return(NULL)
  }
  list(step = step, gain = sum(d$score * step))
}

# Maximize from theta = c(a, b, cut-points). The method of scoring (D&A
# p. 490, Eq. 7), theta + A^-1 score halved until the log-likelihood does
# not decrease, approaches the maximum. It can stall close to it, where
# the expected information differs from the curvature of the
# log-likelihood: Newton steps with the observed information finish (a
# scoring step where the observed information gives no ascent direction),
# until a full step gains (score . step, twice the expected increase of the
# log-likelihood) no more than the rounding slack of the log-likelihood.
# The step itself can stay above any fixed precision when the rounding of
# the score dominates (very unbalanced data, n0 / n1 > 1e7); the full step
# taken last keeps the estimates within a few ulps of the maximum.
binormal_scoring <- function(theta, k, l) {
  ll <- binormal_loglik(theta, k, l)
  # slack for the Newton steps, which may lower the log-likelihood by its
  # rounding error near the maximum
  tolerance <- tolerance_loglik * max(1, abs(ll))
  for (iteration in 1:200) {
    st <- binormal_step(theta, k, l, observed = FALSE)
    if (is.null(st) || st$gain <= tolerance_scoring_gain * max(1, abs(ll))) {
      break # close to the maximum
    }
    for (halving in 0:30) {
      candidate <- theta + st$step / 2^halving
      ll.candidate <- binormal_loglik(candidate, k, l)
      if (ll.candidate >= ll) {
        break
      }
    }
    if (ll.candidate < ll) {
      break
    }
    theta <- candidate
    ll <- ll.candidate
  }
  for (iteration in 1:50) {
    st <- binormal_step(theta, k, l, observed = TRUE)
    if (!is.null(st) && st$gain <= 0) {
      # the observed information is not positive definite here: the
      # Newton step is not an ascent direction, the scoring step is
      st <- binormal_step(theta, k, l, observed = FALSE)
    }
    if (is.null(st)) {
      break
    }
    for (halving in 0:30) {
      candidate <- theta + st$step / 2^halving
      ll.candidate <- binormal_loglik(candidate, k, l)
      if (ll.candidate >= ll - tolerance) {
        break
      }
    }
    if (!(ll.candidate >= ll - tolerance)) {
      break # not near a maximum
    }
    theta <- candidate
    ll <- ll.candidate
    if (halving == 0 && st$gain <= tolerance) {
      return(list(a = theta[1], b = theta[2], cutpoints = theta[-(1:2)], logLik = ll, converged = TRUE))
    }
  }
  list(a = theta[1], b = theta[2], cutpoints = theta[-(1:2)], logLik = ll, converged = FALSE)
}

# Degenerate data "can be fit exactly by a conventional binormal ROC curve
# that consists of only horizontal and vertical line segments", and "the
# maximum-likelihood solution then involves one or more infinite parameter
# values" (Pan & Metz 1997, Acad Radiol 4:380-389, p. 381). These curves
# are the limits of the binormal curve (D&B: Dorfman DD, Berbaum KS (1995)
# Acad Radiol 2:907-915, p. 913):
# - b = 0, "horizontal at some true-positive probability": up the left
#   border, across at that TPF, and up the right border;
# - b = Inf, "vertical at some false-positive probability": along the
#   bottom border, up at that FPF, and along the top border.
# Perfect performance is the horizontal curve at TPF = 1. The data are
# degenerate if all their operating points, those on the borders
# included, are on one such curve. k and l are the controls and the cases
# of the categories (binormal_categories): the test is exact, on the counts.
binormal_degenerate <- function(k, l) {
  # the operating points: the controls and the cases above each cut-point
  x <- rev(cumsum(rev(k)))[-1]
  y <- rev(cumsum(rev(l)))[-1]
  # all the points are on the curve that crosses at a 'v' of one of them
  on_curve <- function(u, v, n) {
    any(vapply(unique(v), function(h) all((u == 0 & v <= h) | v == h | (u == n & v >= h)), logical(1)))
  }
  on_curve(x, y, sum(k)) || on_curve(y, x, sum(l))
}

# The points inside the unit square have no least-squares line with
# 0 < b < Inf: there are less than two, or they share one sensitivity or
# one specificity
binormal_no_ls <- function(df) {
  length(unique(df$se)) < 2 || length(unique(df$sp)) < 2
}

# Maximum-likelihood fit of the bivariate binormal model to two paired
# curves. References:
# - MHR: Metz CE, Herman BA, Roe CA (1998) Med Decis Making 18:110-121;
# - Z&C: Zhai X, Chakraborty DP (2017) Med Phys 44:2207-2222.
# The pairs of results of the controls and of the cases arise from "a pair
# of bivariate-normal distributions with generally different means,
# variances, and correlations" (MHR p. 111): the standard bivariate normal
# distribution with correlation rho[1] for the controls (Z&C Eqs. 14-15),
# and for the cases "a single bivariate peak at (a_x/b_x, a_y/b_y) with
# standard deviations (1/b_x, 1/b_y) and correlation parameter" rho[2] (Z&C
# p. 2220). Each curve alone follows the model of binormal_probs.
# The parameters are theta = c(a1, b1, a2, b2, rho, t, u), with t and u the
# cut-points of the categories of the two curves (binormal_categories: the
# truth-state runs that MHR p. 113 use for continuous data, here for
# ratings as well).
# Partially paired data (MHR p. 112): the observations of only one curve
# follow its univariate binormal model, the margin of the bivariate one
# (p_i. = sum_j p_ij, Eq. 2), and the log-likelihood adds their terms to
# those of the paired observations (Eq. 3).

# Nodes and weights of the Gauss-Legendre quadrature with n points on
# [-1, 1] (Golub and Welsch: the eigenvalues of the Jacobi matrix)
binormal_gauss_legendre <- function(n) {
  i <- seq_len(n - 1)
  jacobi <- matrix(0, n, n)
  jacobi[cbind(i, i + 1)] <- jacobi[cbind(i + 1, i)] <- i / sqrt(4 * i^2 - 1)
  e <- eigen(jacobi, symmetric = TRUE)
  list(x = e$values, w = 2 * e$vectors[1, ]^2)
}

# Standard bivariate normal distribution function with correlation rho at
# every (h[i], k[j]). Its derivative with respect to rho is the density, so
# with rho = sin(angle):
# F(h, k; rho) = pnorm(h) pnorm(k) + 1 / (2 pi) integral from 0 to asin(rho)
#   of exp(-(h^2 + k^2 - 2 h k sin(angle)) / (2 cos(angle)^2)) d angle.
# 64 nodes compute it to machine precision for |rho| up to 0.999, and
# within 1e-10 at the largest correlation of the fit
# (binormal_paired_max_cor).
binormal_pbivnorm <- function(h, k, rho) {
  quadrature <- binormal_gauss_legendre(64)
  hk <- outer(h, k)
  hs <- outer(h^2, k^2, `+`) / 2
  asr <- asin(rho)
  integral <- 0
  for (n in seq_along(quadrature$x)) {
    sn <- sin(asr * (quadrature$x[n] + 1) / 2)
    integral <- integral + quadrature$w[n] * exp((sn * hk - hs) / (1 - sn^2))
  }
  outer(pnorm(h), pnorm(k)) + integral * asr / (4 * pi)
}

# Second difference of a matrix: the probabilities of the cells from the
# distribution function at their corners (Z&C Eq. 23)
binormal_cell_diff <- function(m) {
  i <- nrow(m)
  j <- ncol(m)
  m[-1, -1, drop = FALSE] - m[-i, -1, drop = FALSE] - m[-1, -j, drop = FALSE] + m[-i, -j, drop = FALSE]
}

# Probabilities P of the I x J cells between the standardized cut-points s
# (rows) and v (columns) of a bivariate normal distribution with correlation
# rho. With derivatives: RS[i, j], the derivative of P[i, j] with respect to
# s[i] (that of P[i + 1, j] is -RS[i, j]); CV[i, j], the derivative of
# P[i, j] with respect to v[j] (that of P[i, j + 1] is -CV[i, j]); and DR,
# the derivative of P with respect to rho.
binormal_paired_cells <- function(s, v, rho, derivatives = TRUE) {
  I <- length(s) + 1
  J <- length(v) + 1
  # distribution function at the corners, from -Inf (0) to Inf (the margins)
  corners <- rbind(0, cbind(0, binormal_pbivnorm(s, v, rho), pnorm(s)), c(0, pnorm(v), 1))
  P <- binormal_cell_diff(corners)
  if (!derivatives) {
    return(P)
  }
  q <- sqrt(1 - rho^2)
  # derivatives of the distribution function at the corners
  ds <- cbind(0, dnorm(s) * pnorm(outer(-rho * s, v, `+`) / q), dnorm(s))
  dv <- rbind(0, t(dnorm(v) * pnorm(outer(-rho * v, s, `+`) / q)), dnorm(v))
  drho <- matrix(0, I + 1, J + 1)
  drho[2:I, 2:J] <- exp((rho * outer(s, v) - outer(s^2, v^2, `+`) / 2) / q^2) / (2 * pi * q)
  list(
    P = P,
    RS = ds[, -1, drop = FALSE] - ds[, -(J + 1), drop = FALSE],
    CV = dv[-1, , drop = FALSE] - dv[-(I + 1), , drop = FALSE],
    DR = binormal_cell_diff(drho)
  )
}

# The controls and the cases at theta: their standardized cut-points and
# correlation, and the scale of the cut-points (as binormal_probs)
binormal_paired_groups <- function(theta, I, J) {
  t <- theta[6 + seq_len(I - 1)]
  u <- theta[5 + I + seq_len(J - 1)]
  list(
    t = t, u = u,
    controls = list(s = t, v = u, rho = theta[5], b1 = 1, b2 = 1),
    cases = list(s = theta[2] * t - theta[1], v = theta[4] * u - theta[3], rho = theta[6], b1 = theta[2], b2 = theta[4])
  )
}

# The positions in theta of the univariate parameters of each curve,
# c(a, b, cut-points) as binormal_loglik takes them
binormal_paired_univariate <- function(I, J) {
  list(c(1, 2, 6 + seq_len(I - 1)), c(3, 4, 5 + I + seq_len(J - 1)))
}

# Log-likelihood (MHR Eq. 3) at theta of the data (binormal_paired_fit):
# the I x J tables of the paired controls k and cases l (MHR Eq. 1: sum of
# k_ij log p_ij + sum of l_ij log q_ij), and the unpaired observations of
# each curve (MHR Eq. 2); -Inf outside the parameter space
binormal_paired_loglik <- function(theta, data) {
  k <- data$controls
  l <- data$cases
  g <- binormal_paired_groups(theta, nrow(k), ncol(k))
  if (theta[2] <= 0 || theta[4] <= 0 || any(abs(theta[5:6]) >= 1) || any(diff(g$t) <= 0) || any(diff(g$u) <= 0)) {
    return(-Inf)
  }
  p <- binormal_paired_cells(g$controls$s, g$controls$v, g$controls$rho, FALSE)
  q <- binormal_paired_cells(g$cases$s, g$cases$v, g$cases$rho, FALSE)
  if (any(p[k > 0] <= 0) || any(q[l > 0] <= 0)) {
    return(-Inf)
  }
  ll <- sum(k[k > 0] * log(p[k > 0])) + sum(l[l > 0] * log(q[l > 0]))
  univariate <- binormal_paired_univariate(nrow(k), ncol(k))
  for (curve in 1:2) {
    unpaired <- data$unpaired[[curve]]
    if (sum(unpaired$controls, unpaired$cases) > 0) {
      ll <- ll + binormal_loglik(theta[univariate[[curve]]], unpaired$controls, unpaired$cases)
    }
  }
  ll
}

# Score and expected information at theta (MHR p. 120): for the paired
# controls and cases, the sum over the cells of n p' p'^T / p, as for one
# curve (binormal_derivatives), plus the score and information of the
# unpaired observations of each curve (binormal_derivatives). A cell
# depends on the cut-points at its four sides only.
binormal_paired_derivatives <- function(theta, data) {
  k <- data$controls
  l <- data$cases
  I <- nrow(k)
  J <- ncol(k)
  g <- binormal_paired_groups(theta, I, J)
  it <- 6 + seq_len(I - 1)
  iu <- 5 + I + seq_len(J - 1)
  score <- numeric(length(theta))
  info <- matrix(0, length(theta), length(theta))
  for (group in c("controls", "cases")) {
    r <- if (group == "controls") k else l
    gr <- g[[group]]
    cells <- binormal_paired_cells(gr$s, gr$v, gr$rho)
    RS <- cells$RS
    CV <- cells$CV
    # sums over the cells of m times their derivatives with respect to
    # the cut-points t and u
    cutpoint_sums <- function(m) {
      list(
        t = gr$b1 * rowSums(RS * (m[-I, , drop = FALSE] - m[-1, , drop = FALSE])),
        u = gr$b2 * colSums(CV * (m[, -J, drop = FALSE] - m[, -1, drop = FALSE]))
      )
    }
    # derivatives of the cells with respect to a1, b1, a2, b2 and rho
    if (group == "controls") {
      d <- list(cells$DR)
      id <- 5
    } else {
      CVu <- t(t(CV) * g$u)
      d <- list(
        rbind(0, RS) - rbind(RS, 0), rbind(g$t * RS, 0) - rbind(0, g$t * RS),
        cbind(0, CV) - cbind(CV, 0), cbind(CVu, 0) - cbind(0, CVu),
        cells$DR
      )
      id <- c(1:4, 6)
    }
    w <- ifelse(r > 0, r / cells$P, 0)
    score[id] <- score[id] + vapply(d, function(dm) sum(w * dm), numeric(1))
    sums <- cutpoint_sums(w)
    score[it] <- score[it] + sums$t
    score[iu] <- score[iu] + sums$u

    w <- ifelse(cells$P > 0, sum(r) / cells$P, 0)
    for (m in seq_along(d)) {
      info[id[m], id] <- info[id[m], id] + vapply(d, function(dm) sum(w * d[[m]] * dm), numeric(1))
      sums <- cutpoint_sums(w * d[[m]])
      info[id[m], it] <- info[it, id[m]] <- info[id[m], it] + sums$t
      info[id[m], iu] <- info[iu, id[m]] <- info[id[m], iu] + sums$u
    }
    # cut-points of the same curve: tridiagonal, as for one curve
    add_tridiagonal <- function(index, diagonal, off) {
      n <- length(index)
      info[cbind(index, index)] <<- info[cbind(index, index)] + diagonal
      info[cbind(index[-1], index[-n])] <<- info[cbind(index[-1], index[-n])] + off
      info[cbind(index[-n], index[-1])] <<- info[cbind(index[-n], index[-1])] + off
    }
    add_tridiagonal(
      it, gr$b1^2 * rowSums(RS^2 * (w[-I, , drop = FALSE] + w[-1, , drop = FALSE])),
      -gr$b1^2 * rowSums(RS[-(I - 1), , drop = FALSE] * RS[-1, , drop = FALSE] * w[-c(1, I), , drop = FALSE])
    )
    add_tridiagonal(
      iu, gr$b2^2 * colSums(CV^2 * (w[, -J, drop = FALSE] + w[, -1, drop = FALSE])),
      -gr$b2^2 * colSums(CV[, -(J - 1), drop = FALSE] * CV[, -1, drop = FALSE] * w[, -c(1, J), drop = FALSE])
    )
    # a cut-point of each curve: the four cells around their corner
    RSa <- RS[, -J, drop = FALSE]
    RSb <- RS[, -1, drop = FALSE]
    CVa <- CV[-I, , drop = FALSE]
    CVb <- CV[-1, , drop = FALSE]
    tu <- gr$b1 * gr$b2 * (
      RSa * CVa * w[-I, -J, drop = FALSE] - RSa * CVb * w[-1, -J, drop = FALSE] -
        RSb * CVa * w[-I, -1, drop = FALSE] + RSb * CVb * w[-1, -1, drop = FALSE]
    )
    info[it, iu] <- info[it, iu] + tu
    info[iu, it] <- info[iu, it] + t(tu)
  }
  univariate <- binormal_paired_univariate(I, J)
  for (curve in 1:2) {
    unpaired <- data$unpaired[[curve]]
    if (sum(unpaired$controls, unpaired$cases) > 0) {
      index <- univariate[[curve]]
      d <- binormal_derivatives(theta[index], unpaired$controls, unpaired$cases)
      score[index] <- score[index] + d$score
      info[index, index] <- info[index, index] + binormal_information(d)
    }
  }
  list(score = score, info = info)
}

# The information of binormal_derivatives as a matrix in c(a, b, cut-points)
binormal_information <- function(d) {
  n <- length(d$t.diag)
  info <- matrix(0, n + 2, n + 2)
  info[1:2, 1:2] <- d$ab
  info[-(1:2), 1:2] <- d$border
  info[1:2, -(1:2)] <- t(d$border)
  i <- seq_len(n) + 2
  info[cbind(i, i)] <- d$t.diag
  i <- i[-n]
  info[cbind(i + 1, i)] <- info[cbind(i, i + 1)] <- d$t.off
  info
}

# Largest absolute value of the correlations of the paired fit, and the
# distances to 1 of the starting correlations that are tried in turn
# (binormal_paired_fit)
binormal_paired_max_cor <- 0.9999
binormal_paired_start_margins <- c(1e-4, 1e-3, 1e-2, 1e-1)

# Maximize from theta by the method of scoring (MHR p. 119), with the step
# halved until the log-likelihood does not decrease (their damped method),
# until a full step gains (score . step) no more than the rounding slack
# of the log-likelihood (as binormal_scoring). With highly correlated
# predictors the expected information differs from the curvature of the
# log-likelihood and the method of scoring stalls close to the maximum:
# BFGS steps finish.
# fixed: the positions in theta of the parameters that keep their value.
binormal_paired_scoring <- function(theta, data, fixed = integer(0)) {
  free <- setdiff(seq_along(theta), fixed)
  ll <- binormal_paired_loglik(theta, data)
  if (!is.finite(ll)) {
    return(list(theta = theta, logLik = ll, converged = FALSE))
  }
  tolerance <- tolerance_loglik * max(1, abs(ll))
  # the step information^-1 score and its gain; NULL if it fails, or
  # outside the range of the correlations (where BFGS can stop)
  scoring_step <- function(theta) {
    if (any(abs(theta[5:6]) >= 1)) {
      return(NULL)
    }
    d <- binormal_paired_derivatives(theta, data)
    step <- tryCatch(solve(d$info[free, free], d$score[free]), error = function(e) NULL)
    if (is.null(step) || !all(is.finite(step))) {
      return(NULL)
    }
    list(step = replace(numeric(length(theta)), free, step), gain = sum(d$score[free] * step))
  }
  for (iteration in 1:50) {
    st <- scoring_step(theta)
    if (is.null(st)) {
      break
    }
    for (halving in 0:30) {
      candidate <- theta + st$step / 2^halving
      ll.candidate <- binormal_paired_loglik(candidate, data)
      if (ll.candidate >= ll - tolerance) {
        break
      }
    }
    if (!(ll.candidate >= ll - tolerance)) {
      break
    }
    theta <- candidate
    ll <- ll.candidate
    if (halving == 0 && st$gain <= tolerance) {
      return(list(theta = theta, logLik = ll, converged = TRUE))
    }
  }
  if (is.finite(ll)) {
    bfgs <- optim(theta[free], function(par) -binormal_paired_loglik(replace(theta, free, par), data),
      function(par) -binormal_paired_derivatives(replace(theta, free, par), data)$score[free],
      method = "BFGS", control = list(reltol = tolerance_bfgs_paired, maxit = 1000)
    )
    theta[free] <- bfgs$par
    ll <- -bfgs$value
    st <- scoring_step(theta)
  }
  list(theta = theta, logLik = ll, converged = is.finite(ll) && !is.null(st) && st$gain <= tolerance)
}

# The observations of two paired curves roc1 and roc2, a row per patient
# (the controls, then the cases of 'pairing', roc_utils_pair), and for each
# curve its predictor and its categories (binormal_categories), NA for the
# observations it lacks.
binormal_paired_observations <- function(roc1, roc2, pairing) {
  observations <- function(roc, k) {
    category <- binormal_categories(roc)$category
    controls <- pairing$controls[, k]
    cases <- pairing$cases[, k]
    list(
      x = c(as.numeric(roc$controls)[controls], as.numeric(roc$cases)[cases]),
      category = c(category$controls[controls], category$cases[cases])
    )
  }
  list(
    roc1 = observations(roc1, 1), roc2 = observations(roc2, 2),
    case = rep(c(FALSE, TRUE), c(nrow(pairing$controls), nrow(pairing$cases)))
  )
}

# Fit of the paired curves roc1 and roc2 (empirical), started as MHR
# (p. 119) from the fits of each curve to all its observations, paired or
# not (fit1 and fit2, the 'binormal' element of the smoothed curves), and
# from the product-moment correlations of the paired controls and cases.
# Returns the estimates a, b and rho (of the controls and of the cases),
# the covariance matrix vcov.parameters of (a1, b1, a2, b2), from the
# inverse of the expected information, the AUCs (binormal_var_auc) and their
# covariance matrix by the delta method (MHR p. 120), as fractions, and the
# numbers n of controls and cases in either curve.
# pairing: the positions of the observations of each patient in the curves
# (roc_utils_pair).
# Where the variance of fit1 or fit2 is undefined (binormal_vcov), the pair
# is not fitted: a, b and the AUCs are those of fit1 and fit2, and the
# covariance matrices are NA.
# warn: FALSE to fit again what a caller already fitted, and warned about.
# Clustered curves are not fitted together: binormal_clustered_pair.
binormal_paired_fit <- function(roc1, roc2, fit1, fit2, pairing, warn = TRUE) {
  if (!is.null(roc1$cluster)) {
    return(binormal_clustered_pair(roc1, roc2, fit1, fit2, warn))
  }
  observations <- binormal_paired_observations(roc1, roc2, pairing)
  category1 <- observations$roc1$category
  category2 <- observations$roc2$category
  I <- length(fit1$cutpoints) + 1
  J <- length(fit2$cutpoints) + 1
  paired <- !is.na(category1) & !is.na(category2)
  groups <- list(controls = paired & !observations$case, cases = paired & observations$case)
  data <- lapply(groups, function(group) {
    matrix(tabulate(category1[group] + I * (category2[group] - 1), I * J), I, J)
  })
  # the categories of the observations of one curve only
  unpaired <- function(category, n, alone) {
    list(
      controls = tabulate(category[alone & !observations$case], n),
      cases = tabulate(category[alone & observations$case], n)
    )
  }
  data$unpaired <- list(
    unpaired(category1, I, !is.na(category1) & is.na(category2)),
    unpaired(category2, J, is.na(category1) & !is.na(category2))
  )
  rho <- vapply(groups, function(group) {
    binormal_cor(observations$roc1$x[group], observations$roc2$x[group]) * ifelse(roc1$direction == roc2$direction, 1, -1)
  }, numeric(1))
  start <- unname(c(fit1$a, fit1$b, fit2$a, fit2$b, rho, fit1$cutpoints, fit2$cutpoints))
  undefined <- anyNA(binormal_vcov(fit1, warn)) || anyNA(binormal_vcov(fit2, warn))
  # the positions in theta of the correlations at their bound
  bound <- integer(0)
  if (undefined) {
    fit <- list(theta = start, logLik = NA_real_, converged = TRUE)
  } else {
    # The product-moment correlations can be outside the parameter space
    # (1 or -1), or leave no probability to an observed cell between the
    # cut-points of the two separate fits: they are brought closer to 0
    # until the starting log-likelihood is finite (not from a source).
    for (margin in binormal_paired_start_margins) {
      start[5:6] <- sign(rho) * pmin(abs(rho), 1 - margin)
      if (is.finite(binormal_paired_loglik(start, data))) {
        break
      }
    }
    fit <- binormal_paired_scoring(start, data)
    # A likelihood that increases up to a correlation of 1 or -1 (as it can
    # when no pair of controls, or of cases, is ordered differently by the
    # two curves) has no maximum: the fit is that with this correlation at
    # the bound of CORROC2 and CLABROC (IF (RHO.GT.0.9999) RHO=0.9999).
    while (length(beyond <- 4 + which(abs(fit$theta[5:6]) > binormal_paired_max_cor)) > 0) {
      bound <- c(bound, beyond)
      fit$theta[beyond] <- sign(fit$theta[beyond]) * binormal_paired_max_cor
      fit <- binormal_paired_scoring(fit$theta, data, fixed = bound)
    }
  }
  if (!fit$converged) {
    stop("The paired binormal fit did not converge. Use method=\"bootstrap\" instead.", call. = FALSE)
  }
  if (warn && length(bound) > 0) {
    bound <- sort(bound)
    warning(sprintf(
      "The paired binormal fit is at its limit, with a correlation of %s.",
      paste0(fit$theta[bound], " (", names(groups)[bound - 4], ")", collapse = " and ")
    ), call. = FALSE)
  }
  a <- fit$theta[c(1, 3)]
  b <- fit$theta[c(2, 4)]
  rho <- c(controls = fit$theta[5], cases = fit$theta[6])
  # MHR p. 118, with M_n and M_p the controls and cases of each curve,
  # paired or not (pp. 113-114)
  n <- min(vapply(data$unpaired, function(unpaired) {
    c(sum(data$controls, unpaired$controls), sum(data$cases, unpaired$cases))
  }, numeric(2)))
  if (warn && ((max(rho) > 0.9 && n <= 50) || (max(rho) > 0.85 && n <= 40))) {
    warning("The ML method can be misleading with highly correlated ROC curves and few controls or cases.", call. = FALSE)
  }
  if (undefined) {
    vcov.parameters <- matrix(NA_real_, 4, 4)
    vcov.auc <- matrix(NA_real_, 2, 2)
  } else {
    # of the parameters that are estimated: the information of a
    # correlation at its bound can be numerically 0, and the full matrix
    # singular (not from a source: CORROC2 inverts the full matrix)
    free <- setdiff(seq_along(fit$theta), bound)
    vcov.parameters <- solve(binormal_paired_derivatives(fit$theta, data)$info[free, free])[1:4, 1:4]
    gradient <- cbind(
      c(f.full(a[1], b[1]), g.full(a[1], b[1]), 0, 0),
      c(0, 0, f.full(a[2], b[2]), g.full(a[2], b[2]))
    )
    vcov.auc <- crossprod(gradient, vcov.parameters %*% gradient)
  }
  list(
    a = a, b = b, rho = rho, auc = pnorm(a / sqrt(1 + b^2)), vcov = vcov.auc,
    vcov.parameters = vcov.parameters, logLik = fit$logLik,
    n = c(
      controls = sum(data$controls, data$unpaired[[1]]$controls, data$unpaired[[2]]$controls),
      cases = sum(data$cases, data$unpaired[[1]]$cases, data$unpaired[[2]]$cases)
    )
  )
}

# Product-moment correlation of two paired predictors; 0 if it is
# undefined (a constant predictor)
binormal_cor <- function(x, y) {
  x <- as.numeric(x)
  y <- as.numeric(y)
  if (length(unique(x)) == 1 || length(unique(y)) == 1) {
    return(0)
  }
  stats::cor(x, y)
}

# Maximum-likelihood fit of the "proper" binormal model (PBM). References:
# - Metz CE, Pan X (1999) J Math Psychol 43:1-33 (M&P)
# - Pesce LL, Metz CE (2007) Acad Radiol 14:814-829 (P&M)
smooth_roc_proper <- function(roc, n) {
  load.suggested.package("mvtnorm")
  categories <- binormal_categories(roc)
  k <- categories$controls
  l <- categories$cases
  if (length(k) < 2) {
    stop("ROC curve not smoothable (not enough points).")
  }
  # Perfect performance. M&P p. 27: no curve parameters can be estimated from
  # perfectly separated data. More generally, when every operating point has
  # FPF = 0 or TPF = 1 (no control above it, or no case below it; this also
  # covers ties straddling a separation), the likelihood is maximal only in
  # the limit AUC = 1. As PROPROC (return code 3: AUC = 1, d_a = 0, c = 1),
  # return that limit with a warning: Eq. 36 gives A = 1 at d_a = 0, c = 1
  # (rho = 0, F = 1/4). There is no maximum, hence no logLik or cut-points.
  I <- length(k)
  if (all(rev(cumsum(rev(k)))[-1] == 0 | cumsum(l)[-I] == 0)) {
    warning("Perfect performance: the proper binormal fit is the limit of AUC = 1 (d_a = 0, c = 1).", call. = FALSE)
    return(list(
      sensitivities = rep(1, n) * ifelse(roc$percent, 100, 1),
      specificities = seq(0, 1, length.out = n) * ifelse(roc$percent, 100, 1),
      proper = list(
        da = 0, c = 1, cutpoints = rep(NA_real_, I - 1), logLik = NA_real_,
        categories = data.frame(controls = k, cases = l)
      )
    ))
  }
  if (I == 2) {
    fit <- proper_binormal_single_point(k, l)
    if (fit$c == 0 && fit$da > 0) {
      warning("A proper curve through a single point is arbitrary: the symmetric one (c = 0) is returned.", call. = FALSE)
    }
  } else {
    fit <- proper_binormal_fit(k, l, proper_binormal_start(k, l))
  }
  if (fit$convergence != 0) {
    stop("ROC curve not smoothable (the proper binormal fit did not converge).")
  }

  # The curve (M&P Eqs. 33-34), at cut-points where FPF and TPF alternately
  # take equally spaced values, as for the fitdistr smoothing
  p <- seq(0, 1, length.out = n + 2)[-c(1, n + 2)]
  odd <- seq_len(n) %% 2 == 1
  v <- c(
    proper_binormal_invert(proper_binormal_fpf, p[odd], fit$da, fit$c),
    proper_binormal_invert(proper_binormal_tpf, p[!odd], fit$da, fit$c)
  )
  v <- sort(v)
  return(list(
    sensitivities = proper_binormal_tpf(v, fit$da, fit$c) * ifelse(roc$percent, 100, 1),
    specificities = (1 - proper_binormal_fpf(v, fit$da, fit$c)) * ifelse(roc$percent, 100, 1),
    proper = list(
      da = fit$da, c = fit$c, cutpoints = fit$cutpoints, logLik = fit$logLik,
      categories = data.frame(controls = k, cases = l)
    )
  ))
}

# Categories of continuous data (MH&S pp. 1036-1037, M&P pp. 24-25, P&M
# p. 816): the rank-ordered data are split into runs of a single truth
# state, and tied control and case values form a category of their own.
# Interpreting them as categorical data "allows maximum likelihood
# estimation of an ROC curve" (MH&S Appendix, pp. 1049-1051). From the
# least to the most "positive" category. 'category' is that of each control
# and case.
binormal_categories <- function(roc) {
  # the predictor, increasing with the cases
  scores <- function(x) {
    if (is.ordered(x)) {
      x <- as.integer(x)
    }
    if (roc$direction == ">") -x else x
  }
  controls <- scores(roc$controls)
  cases <- scores(roc$cases)
  values <- sort(unique(c(controls, cases)))
  k <- tabulate(match(controls, values), length(values))
  l <- tabulate(match(cases, values), length(values))
  # 0: tied controls and cases, 1: controls only, 2: cases only
  state <- ifelse(k > 0 & l > 0, 0L, ifelse(k > 0, 1L, 2L))
  run <- cumsum(c(TRUE, state[-1] != state[-length(state)] | state[-1] == 0L))
  list(
    controls = as.vector(rowsum(k, run)), cases = as.vector(rowsum(l, run)),
    category = list(controls = run[match(controls, values)], cases = run[match(cases, values)]),
    # the categories of other values of the predictor (NA for values not in the curve)
    of = function(x) run[match(scores(x), values)]
  )
}

# FPF and TPF of the PBM (M&P p. 12, Eqs. 33 and 34) at the cut-points v
# (M&P Eq. 35: Inf and -Inf are allowed and give 0 and 1).
# The arguments of the Phi functions in Eqs. 33-34: A is the first one, B the
# second one, without H(c). B is not used for c = 0, where the curly brackets
# vanish (M&P p. 8).
proper_binormal_args <- function(v, da, c, slope, sign) {
  s <- da * sqrt(1 + c^2)
  list(A = -slope * v + sign * s / 2, B = if (c != 0) -slope * v + s / (2 * c))
}
proper_binormal_fpf <- function(v, da, c) {
  proper_binormal_rate(proper_binormal_args(v, da, c, 1 - c, -1), c)
}
proper_binormal_tpf <- function(v, da, c) {
  proper_binormal_rate(proper_binormal_args(v, da, c, 1 + c, 1), c)
}
proper_binormal_rate <- function(args, c) {
  if (c == 0) {
    pnorm(args$A)
  } else if (c < 0) {
    pnorm(args$A) + pnorm(args$B)
  } else { # Phi(B) - H(c), as an upper tail
    pnorm(args$A) - pnorm(args$B, lower.tail = FALSE)
  }
}
# Derivative of FPF or TPF with respect to v
proper_binormal_rate_dv <- function(args, c, slope) {
  d <- dnorm(args$A)
  if (c != 0) {
    d <- d + dnorm(args$B)
  }
  -slope * d
}
# Phi(x[i]) - Phi(x[i + 1]) for decreasing x, from the tail where it does
# not cancel
binormal_pdiff <- function(x) {
  n <- length(x)
  upper <- x[-1] > 0
  lower.tail <- pnorm(x)
  upper.tail <- pnorm(x, lower.tail = FALSE)
  d <- lower.tail[-n] - lower.tail[-1]
  d[upper] <- upper.tail[-1][upper] - upper.tail[-n][upper]
  d
}
# Probabilities of the categories (M&P p. 9, Eqs. 24 and 25) between the
# cut-points 'v' (the bounds of the range included). H(c) cancels out in the
# differences.
proper_binormal_probs <- function(args) {
  p <- binormal_pdiff(args$A)
  if (!is.null(args$B)) {
    p <- p + binormal_pdiff(args$B)
  }
  p
}

# Range of the cut-points v (M&P p. 12, Eq. 35)
proper_binormal_range <- function(da, c) {
  bound <- da * sqrt(1 + c^2) / (4 * c)
  if (c < 0) {
    c(bound, Inf)
  } else if (c > 0) {
    c(-Inf, bound)
  } else {
    c(-Inf, Inf)
  }
}

# Log-likelihood (M&P p. 4, Eq. 2) and its gradient with respect to the
# cut-points v
proper_binormal_loglik <- function(v, da, c, k, l, gradient = FALSE) {
  range <- proper_binormal_range(da, c)
  vv <- c(range[1], v, range[2])
  fpf.args <- proper_binormal_args(vv, da, c, 1 - c, -1)
  tpf.args <- proper_binormal_args(vv, da, c, 1 + c, 1)
  p <- proper_binormal_probs(fpf.args)
  q <- proper_binormal_probs(tpf.args)
  if (any(p[k > 0] <= 0) || any(q[l > 0] <= 0)) {
    return(if (gradient) rep(0, length(v)) else -Inf)
  }
  if (!gradient) {
    return(sum(k[k > 0] * log(p[k > 0])) + sum(l[l > 0] * log(q[l > 0])))
  }
  kp <- k / p
  kp[k == 0] <- 0
  lq <- l / q
  lq[l == 0] <- 0
  I <- length(k)
  inner <- 2:I # v[j] is the upper bound of category j and the lower of j + 1
  dfpf <- proper_binormal_rate_dv(lapply(fpf.args, `[`, inner), c, 1 - c)
  dtpf <- proper_binormal_rate_dv(lapply(tpf.args, `[`, inner), c, 1 + c)
  (kp[-1] - kp[-I]) * dfpf + (lq[-1] - lq[-I]) * dtpf
}

# Initial cut-points (P&M p. 819): each cut-point is the MLE of the data
# dichotomized at it, found with Brent's method, and bounds the next one.
# The maximum is bracketed first: each binomial term of the dichotomized
# log-likelihood is unimodal in v, with its mode where FPF (or TPF) equals
# the observed fraction, so their sum has its maximum between the two modes.
proper_binormal_start_v <- function(da, c, k, l) {
  I <- length(k)
  interval <- proper_binormal_interval(da, c)
  lower <- interval[1]
  upper <- interval[2]
  xlogy <- function(x, y) if (x > 0) x * log(y) else 0
  dichotomized.loglik <- function(v, above.controls, above.cases) {
    fpf <- proper_binormal_fpf(v, da, c)
    tpf <- proper_binormal_tpf(v, da, c)
    ll <- xlogy(above.controls, fpf) + xlogy(sum(k) - above.controls, 1 - fpf) +
      xlogy(above.cases, tpf) + xlogy(sum(l) - above.cases, 1 - tpf)
    # optimize() needs finite values
    if (is.finite(ll)) ll else -.Machine$double.xmax
  }
  v <- numeric(I - 1)
  previous <- lower
  for (j in seq_len(I - 1)) {
    above.controls <- sum(k[-(1:j)])
    above.cases <- sum(l[-(1:j)])
    modes <- c(
      proper_binormal_invert(proper_binormal_fpf, above.controls / sum(k), da, c),
      proper_binormal_invert(proper_binormal_tpf, above.cases / sum(l), da, c)
    )
    bracket <- pmax(previous, range(modes))
    v[j] <- if (bracket[1] == bracket[2]) {
      bracket[1]
    } else {
      optimize(dichotomized.loglik, bracket,
        above.controls = above.controls, above.cases = above.cases,
        maximum = TRUE
      )$maximum
    }
    previous <- v[j]
  }
  # Strictly increasing and strictly inside the range of Eq. 35
  gap <- (upper - lower) * tolerance_cutpoint_gap
  v <- lower + gap * seq_len(I - 1) + cummax(v - lower)
  if (c > 0) {
    v <- pmin(v, upper - gap * rev(seq_len(I - 1)))
  }
  v
}

# Starting values of (da, c). P&M p. 818: from the least-squares
# conventional binormal fit, with da = 0 when |c| > 2 da (footnote, with c
# then from the relationship between FPF and TPF at da = 0)
proper_binormal_start <- function(k, l) {
  # The empirical operating points (P&M p. 818) at the boundaries of the
  # categories, inside the unit square, from the counts: the same whatever
  # the scale of the curve (percent)
  fpf <- rev(cumsum(rev(k)))[-1] / sum(k)
  tpf <- rev(cumsum(rev(l)))[-1] / sum(l)
  interior <- fpf > 0 & fpf < 1 & tpf > 0 & tpf < 1
  fpf <- fpf[interior]
  tpf <- tpf[interior]
  if (length(fpf) == 0) {
    return(NULL)
  }
  df <- data.frame(sp = qnorm(fpf, lower.tail = FALSE), se = qnorm(tpf))
  # The sign of c: from the least-squares fit; for points without such a
  # line, from its limit: a vertical line (one specificity) has b = Inf,
  # so c = 1, and a horizontal line (one sensitivity) b = 0, so c = -1. A
  # single point has no line: both signs are tried.
  signs <- c(-1, 1)
  if (length(unique(df$sp)) == 1 && length(unique(df$se)) > 1) {
    signs <- 1
  } else if (length(unique(df$se)) == 1 && length(unique(df$sp)) > 1) {
    signs <- -1
  } else if (dim(df)[1] > 1) {
    params <- binormal_ls(df)
    a <- params[["a"]]
    b <- params[["b"]]
    if (b > 0) {
      # M&P p. 9, Eq. 26, and p. 11, Eq. 32
      start <- c(da = sqrt(2) * a / sqrt(1 + b^2), c = (b - 1) / (b + 1))
      if (abs(start[["c"]]) <= 2 * start[["da"]]) {
        return(start)
      }
      signs <- sign(start[["c"]])
    }
  }
  # Eqs. 33-34 at da = 0: FPF = 2 Phi(-(1 - c) v) and TPF = 2 Phi(-(1 + c) v)
  # if c < 0 (v >= 0), and 1 - FPF and 1 - TPF in the same form if c > 0
  # (v <= 0). A least-squares line through the origin of qnorm(TPF / 2) on
  # qnorm(FPF / 2) (or of the same in 1 - TPF and 1 - FPF) has the slope
  # (1 + c) / (1 - c). The fit with c of the expected sign and the smallest
  # residuals is kept (a point on the negative diagonal has no slope: NaN).
  # NULL if there is none.
  best <- NULL
  rss <- Inf
  for (sign in signs) {
    x <- qnorm(if (sign < 0) fpf / 2 else (1 - fpf) / 2)
    y <- qnorm(if (sign < 0) tpf / 2 else (1 - tpf) / 2)
    b <- sum(x * y) / sum(x^2)
    c <- (b - 1) / (b + 1)
    if (isTRUE(sign * c > 0) && sum((y - b * x)^2) < rss) {
      best <- c(da = 0, c = max(-0.99, min(0.99, c)))
      rss <- sum((y - b * x)^2)
    }
  }
  best
}

# AUC of the PBM (M&P p. 12, Eq. 36):
# Phi(da / sqrt(2)) + 2 F(-da / sqrt(2), 0; rho), with rho = -(1 - c^2) / (1 + c^2),
# F being the bivariate normal distribution function, from mvtnorm (TVPACK:
# its algorithm for bivariate semi-infinite regions; the default algorithm is
# randomized). F = 0 at c = 0 (M&P p. 12), where rho = -1.
proper_binormal_auc <- function(da, c) {
  F <- 0
  if (c != 0) {
    load.suggested.package("mvtnorm")
    rho <- -(1 - c^2) / (1 + c^2)
    F <- mvtnorm::pmvnorm(
      upper = c(-da / sqrt(2), 0), corr = matrix(c(1, rho, rho, 1), 2),
      algorithm = mvtnorm::TVPACK()
    )[1]
  }
  pnorm(da / sqrt(2)) + 2 * F
}

# Partial AUC of the PBM between the specificities or sensitivities
# partial.auc (decreasing): the integral of TPF dFPF (M&P Eqs. 33-34)
# between the cut-points v of the bounds. With w one of the two Phi
# arguments of FPF, each Phi argument of TPF is linear in w, with the slope
# b = (1 + c) / (1 - c) (M&P Eq. 26, inverted): every product is a
# binormal_area().
# Mirrored across the negative diagonal, the curve is the PBM with -c: the
# sensitivity focus is the area of that curve between the FPF 1 - se.
proper_binormal_partial_auc <- function(da, c, partial.auc, focus) {
  if (abs(c) == 1) { # perfect performance
    return(-diff(partial.auc))
  }
  if (focus == "sensitivity") {
    c <- -c
  }
  fpf <- 1 - partial.auc
  v <- proper_binormal_invert(proper_binormal_fpf, fpf, da, c)
  fpf.args <- proper_binormal_args(v, da, c, 1 - c, -1)
  tpf.intercepts <- proper_binormal_args(0, da, c, 1 + c, 1)
  b <- (1 + c) / (1 - c)
  area <- 0
  for (w in fpf.args[lengths(fpf.args) > 0]) {
    intercept <- w[1] + (1 - c) * v[1]
    for (tpf.intercept in unlist(tpf.intercepts)) {
      area <- area + binormal_area(tpf.intercept - b * intercept, b, w)
    }
  }
  # H(c) of Eqs. 33-34: 1 if c > 0, over the FPF of the cut-points
  area - (c > 0) * diff(proper_binormal_fpf(v, da, c))
}

# da on the isopleth AUC(da, c) = auc, or 0 if AUC(0, c) >= auc
proper_binormal_isopleth <- function(auc, c) {
  if (proper_binormal_auc(0, c) >= auc) {
    return(0)
  }
  upper <- 1
  while (proper_binormal_auc(upper, c) < auc) {
    if (upper >= 64) {
      return(upper)
    }
    upper <- upper * 2
  }
  uniroot(function(da) proper_binormal_auc(da, c) - auc, c(0, upper), tol = tolerance_root_isopleth)$root
}

# Maximum-likelihood fit. P&M p. 819: all the parameters (da, c and the
# cut-points v) are iterated together, with optim's BFGS in place of their
# Fisher scoring with the trust-region code TOMS 611. A maintainer decision:
# base R's nearest equivalent, nlminb() (Gay's PORT library, also a trust
# region), is kept "for historical compatibility" (?nlminb), and BFGS was
# 1.5-4x faster than the two-subspace scheme first implemented. A step that
# leaves d_a >= 0, |c| < 1 or the range of Eq. 35, or makes the cut-points
# cross, is rejected (P&M pp. 819-820, with d_a > 0): the objective is Inf
# there, and BFGS
# backtracks. da and c are searched as |x| and tanh(y). Starts: the
# least-squares estimate
# (proper_binormal_start, NULL if there is none; P&M p. 818), and a
# symmetrical curve (c = 0) and two curves skewed in opposite directions,
# with the same AUC (P&M p. 819). These are on the isopleth of the empirical
# (trapezoidal) AUC (M&P p. 19), with the skewed ones at 90% of the largest
# |c| the isopleth reaches (chosen on simulations): P&M do not give the skew,
# and they discarded the grid search of M&P (P&M p. 818). If the starts
# reach different maxima, 5 more are spread on the isopleth of the best one,
# between its smallest and largest c.
proper_binormal_fit <- function(k, l, start) {
  starts <- c(if (!is.null(start)) list(start), proper_binormal_isopleth_starts(k, l))
  fits <- lapply(unique(starts), proper_binormal_fit_from, k = k, l = l)
  loglik <- vapply(fits, `[[`, numeric(1), "logLik")
  reached <- is.finite(loglik)
  if (sum(reached) > 1 && diff(range(loglik[reached])) > tolerance_distinct_maxima * max(1, abs(max(loglik)))) {
    best <- fits[[which.max(loglik)]]
    cs <- vapply(fits[reached], `[[`, numeric(1), "c")
    cs <- seq(min(cs), max(cs), length.out = 7)[2:6]
    auc <- proper_binormal_auc(best$da, best$c)
    more <- lapply(cs, function(c) c(da = proper_binormal_isopleth(auc, c), c = c))
    fits <- c(fits, lapply(more, proper_binormal_fit_from, k = k, l = l))
    loglik <- vapply(fits, `[[`, numeric(1), "logLik")
  }
  best <- fits[[which.max(loglik)]]
  # The chance line (da = 0 and c = 0, P&M p. 820, note) can be the maximum.
  # The log-likelihood has a cusp there (P&M p. 828): it falls linearly away
  # from it, and the search stalls next to it. Its maximum is in closed form
  # (proper_binormal_chance_line): if no fit is better, it is the fit.
  chance <- proper_binormal_chance_line(k, l)
  if (!isTRUE(best$logLik > chance$logLik + tolerance_loglik * max(1, abs(chance$logLik)))) {
    best <- chance
  }
  best
}

# A single point (two categories) gives two rates for three parameters (da,
# c and its cut-point): a family of proper curves passes through it, all with
# the saturated likelihood, and the optimizer would stop on one of them by
# rounding noise. The symmetric one (c = 0) is returned, in closed form: at
# c = 0, FPF = Phi(-v - da / 2) and TPF = Phi(-v + da / 2) (M&P Eqs. 33-34).
# A point on or below the chance line has a single fit, the chance line (a
# concave curve touches the diagonal only if it is the diagonal). The test
# is exact, on the counts.
proper_binormal_single_point <- function(k, l) {
  if (as.numeric(l[2]) * sum(k) <= as.numeric(k[2]) * sum(l)) {
    return(proper_binormal_chance_line(k, l))
  }
  z.fpf <- qnorm(k[2] / sum(k))
  z.tpf <- qnorm(l[2] / sum(l))
  da <- z.tpf - z.fpf
  v <- -(z.tpf + z.fpf) / 2
  list(da = da, c = 0, cutpoints = v, logLik = proper_binormal_loglik(v, da, 0, k, l), convergence = 0)
}

# Maximum of the likelihood on the chance line, where FPF = TPF = Phi(-v):
# each category has the pooled proportion of the controls and cases, and the
# cut-points are at the pooled cumulative proportions (from the counts). Its
# logLik is computed as that of the other fits, at the cut-points.
proper_binormal_chance_line <- function(k, l) {
  cutpoints <- qnorm(cumsum(k + l)[-length(k)] / sum(k, l))
  list(
    da = 0, c = 0, cutpoints = cutpoints,
    logLik = proper_binormal_loglik(cutpoints, 0, 0, k, l), convergence = 0
  )
}

proper_binormal_isopleth_starts <- function(k, l) {
  # empirical AUC from the counts: P(case > control) + P(tie) / 2
  cases.above <- rev(cumsum(rev(l))) - l
  # (as.numeric: the product of two integer counts can overflow)
  auc <- sum(k * (cases.above + l / 2)) / (as.numeric(sum(k)) * sum(l))
  # At AUC <= 0.5 the isopleth is the chance line alone, a stationary point
  # of the search: the starts are taken on the isopleth of 1 - AUC instead, and
  # at least on that of the smallest AUC above 0.5 the counts allow (no
  # source covers these data)
  auc <- max(auc, 1 - auc, 0.5 + 1 / (2 * sum(k) * sum(l)))
  # the isopleth reaches da = 0 at +-c.max (the AUC grows with |c| at da = 0)
  c.max <- uniroot(function(c) proper_binormal_auc(0, c) - auc, c(0, 1), tol = tolerance_root_isopleth)$root
  lapply(c(0, -0.9, 0.9) * c.max, function(c) c(da = proper_binormal_isopleth(auc, c), c = c))
}

proper_binormal_fit_from <- function(start, k, l) {
  I <- length(k)
  minus.loglik <- function(par) {
    da <- abs(par[1])
    c <- tanh(par[2])
    v <- par[-(1:2)]
    range <- proper_binormal_range(da, c)
    if (abs(c) >= 1 || v[1] <= range[1] || v[I - 1] >= range[2] || any(diff(v) <= 0)) {
      return(Inf)
    }
    -proper_binormal_loglik(v, da, c, k, l)
  }
  gradient <- function(par) {
    # analytic for the cut-points; central differences for (x, y), one-sided
    # next to a rejected point
    g <- -proper_binormal_loglik(par[-(1:2)], abs(par[1]), tanh(par[2]), k, l, gradient = TRUE)
    f <- minus.loglik(par)
    h <- tolerance_difference_step
    numerical <- vapply(1:2, function(i) {
      up <- par
      up[i] <- up[i] + h
      down <- par
      down[i] <- down[i] - h
      f.up <- minus.loglik(up)
      # at x = 0, da = |x| is symmetric: the central difference is 0 and the
      # search could never leave da = 0
      f.down <- if (i == 1 && par[1] == 0) Inf else minus.loglik(down)
      if (is.finite(f.up) && is.finite(f.down)) {
        (f.up - f.down) / (2 * h)
      } else if (is.finite(f.up)) {
        (f.up - f) / h
      } else if (is.finite(f.down)) {
        (f - f.down) / h
      } else {
        0
      }
    }, numeric(1))
    c(numerical, g)
  }
  par <- c(start[["da"]], atanh(start[["c"]]), proper_binormal_start_v(start[["da"]], start[["c"]], k, l))
  best <- list(par = par, value = minus.loglik(par))
  if (!is.finite(best$value)) { # the start does not fit the data
    return(list(da = start[["da"]], c = start[["c"]], logLik = -Inf, cutpoints = NULL, convergence = 1))
  }
  # optim's BFGS (vmmin) can return a point it did not evaluate (the last
  # trial point of a line search where no parameter changed by more than its
  # own test, which can be outside the range, e.g. c changing sign around
  # 0), or the objective of another point. The fit is the best point with a
  # finite objective that optim evaluated, so that its parameters and logLik
  # come from the same evaluation; convergence is optim's.
  objective <- function(par) {
    value <- minus.loglik(par)
    if (value < best$value) {
      best <<- list(par = par, value = value)
    }
    value
  }
  o <- optim(par, objective, gradient, method = "BFGS", control = list(maxit = 5000, reltol = tolerance_bfgs_proper))
  list(
    da = abs(best$par[1]), c = tanh(best$par[2]), logLik = -best$value,
    cutpoints = best$par[-(1:2)], convergence = o$convergence
  )
}

# Cut-points v where 'rate' (proper_binormal_fpf or _tpf, decreasing in v)
# equals p, within proper_binormal_interval (its bounds for p beyond the
# rates there)
proper_binormal_invert <- function(rate, p, da, c) {
  interval <- proper_binormal_interval(da, c)
  bounds <- rate(interval, da, c)
  vapply(p, function(p) {
    if (p >= bounds[1]) {
      interval[1]
    } else if (p <= bounds[2]) {
      interval[2]
    } else {
      uniroot(function(v) rate(v, da, c) - p, interval, tol = tolerance_root_cutpoints)$root
    }
  }, numeric(1))
}

# The range of Eq. 35 within [-far, far], to search the cut-points: beyond
# far, all the arguments of the Phi functions of FPF and TPF in Eqs. 33-34
# are 40 or more away from 0 (with the sign of the limit), so FPF and TPF
# are 0 or 1 to machine precision. The bound of Eq. 35 itself can be very
# far as c tends to 0.
proper_binormal_interval <- function(da, c) {
  range <- proper_binormal_range(da, c)
  far <- (40 + da * sqrt(1 + c^2)) / (1 - abs(c))
  c(max(range[1], -far), min(range[2], far))
}

# The variance of the proper fit assumes independent observations. The
# bootstrap fits the curve again at each replicate: it runs only if asked for
# 'boot': the 'method' of the bootstrap of what was computed, NULL if it has none
proper_binormal_stop_if_clustered <- function(smooth.roc, boot = "bootstrap") {
  if (!is.null(smooth.roc$proper) && roc_utils_is_clustered(smooth.roc)) {
    stop(sprintf(
      "The ML method is not supported for clustered ROC curves smoothed with method=\"proper\". Use %smethod=\"binormal\" smoothing instead.",
      if (is.null(boot)) "" else sprintf("method=\"%s\" (slow) or ", boot)
    ), call. = FALSE)
  }
}

# Variance of the AUC of a curve that roc_utils_has_ml(), as a fraction
var_roc_ml <- function(smooth.roc) {
  if (!is.null(smooth.roc$binormal)) {
    binormal_var_auc(smooth.roc$binormal)
  } else {
    proper_binormal_stop_if_clustered(smooth.roc)
    proper_binormal_var_auc(smooth.roc$proper)
  }
}

# Variance of the AUC of the binormal fit by the delta method, O&M Eq. 6
# (Obuchowski NA, McClish DK (1997) Stat Med 16:1529-1542, p. 1531):
# var = f^2 var(a) + g^2 var(b) + 2 f g cov(a, b), with f and g the
# derivatives of the AUC with respect to a and b (O&M Table I, f.full and
# g.full; their A and B are a and b), and the variance-covariance matrix of
# a and b (binormal_vcov).
binormal_var_auc <- function(fit) {
  fg <- c(f.full(fit$a, fit$b), g.full(fit$a, fit$b))
  sum(fg * (binormal_vcov(fit) %*% fg))
}

# As var_roc_ml, for the sensitivities at the specificities 'at' (of = "se")
# or the specificities at the sensitivities 'at' ("sp"), as fractions:
# z = qnorm(rate) and its standard error sd
rates_roc_ml <- function(smooth.roc, of, at) {
  if (!is.null(smooth.roc$binormal)) {
    binormal_rates(smooth.roc$binormal, of, at)
  } else {
    proper_binormal_stop_if_clustered(smooth.roc)
    proper_binormal_rates(smooth.roc$proper, of, at)
  }
}

# The sensitivities at the specificities 'at' (of = "se") of the binormal
# fit, or the specificities at the sensitivities 'at' ("sp"), as fractions:
# z = qnorm(rate) (binormal_deviate), and its standard error sd by the delta
# method from the variance-covariance matrix of a and b (binormal_vcov).
binormal_rates <- function(fit, of, at) {
  point <- binormal_deviate(fit$a, fit$b, of, at)
  list(z = point$deviate, sd = sqrt(rowSums((point$gradient %*% binormal_vcov(fit)) * point$gradient)))
}

# z = qnorm(rate) of the points of binormal_rates() on curves of parameters a
# and b (several curves, or several 'at'), and its derivatives with respect
# to a and b (one row each). The curve is the line Z(TPF) = a + b Z(FPF),
# with Z = qnorm.
# - "se": Z(TPF) at a fixed FPF, of derivatives (1, Z(FPF)), hence of
#   variance var(a) + 2 Z(FPF) cov(a, b) + Z(FPF)^2 var(b) (McNeil BJ,
#   Hanley JA (1984) Med Decis Making 4:137-150, Eqs. 2-3 p. 140, where Z is
#   the upper-tail deviate, hence a minus sign);
# - "sp": -Z(FPF) = (a - Z(TPF)) / b at a fixed TPF, the line of parameters
#   a / b and 1 / b of Ma G, Hall WJ (1993) Med Decis Making 13:191-197,
#   Eq. 8' p. 194. Its variance with their covariance matrix is the one above
#   at that Z(FPF), divided by b^2.
binormal_deviate <- function(a, b, of, at) {
  if (of == "se") {
    z.fpf <- qnorm(at, lower.tail = FALSE)
    list(deviate = a + b * z.fpf, gradient = cbind(1, z.fpf + 0 * a, deparse.level = 0))
  } else {
    deviate <- (a - qnorm(at)) / b
    list(deviate = deviate, gradient = cbind(1, -deviate, deparse.level = 0) / b)
  }
}

# Variance-covariance matrix of a and b of the binormal fit: the (a, b)
# block of A^-1, the inverse of the expected information at the maximum
# (D&A p. 490, with the elements of G&M Eq. 4: binormal_derivatives),
# which is the inverse of the Schur complement of its block of cut-points.
# NA where that complement is singular (binormal_singular), and unreliable
# where it is nearly singular (tolerance_nearly_singular): with a warning
# unless 'warn' is FALSE.
# For clustered data, the cluster-robust matrix (binormal_influence), which is
# this one if the observations are independent.
binormal_vcov <- function(fit, warn = TRUE) {
  d <- binormal_derivatives(c(fit$a, fit$b, fit$cutpoints), fit$categories$controls, fit$categories$cases)
  info <- binormal_schur(d)$complement
  vcov <- matrix(NA_real_, 2, 2, dimnames = list(c("a", "b"), c("a", "b")))
  if (!binormal_singular(info)) {
    vcov[] <- if (is.null(fit$clusters)) solve(info) else crossprod(binormal_influence(fit))
    if (warn && binormal_singular(info, tolerance_nearly_singular)) {
      warning("The ML variance of the binormal fit is unreliable: the log-likelihood is nearly flat in one direction.", call. = FALSE)
    }
  } else if (warn) {
    warning("The ML variance of the binormal fit is undefined: the log-likelihood is flat in one direction.", call. = FALSE)
  }
  vcov
}

# The factor of the variance-covariance matrix of a and b of clustered data, a
# row per cluster: crossprod() gives the "robust estimator" of Toledano AY,
# Gatsonis C (1996) Stat Med 15:1807-1826, Eq. 4 (p. 1812), for independent
# clusters i: I_B (sum_i u_i u_i') I_B, where I_B is the inverse of the
# expected information and u_i the sum of the scores of the observations of
# the cluster. Each row is the (a, b) part of I_B u_i, for which the scores of
# the cut-points are eliminated as in binormal_vcov: with S the Schur
# complement and H the border solved (binormal_schur), S^-1 (u_ab - H' u_z).
# NA if fewer than two clusters have controls or cases, as delong_clustered_cov.
binormal_influence <- function(fit) {
  clusters <- fit$clusters
  if (length(unique(clusters$controls)) < 2 || length(unique(clusters$cases)) < 2) {
    return(matrix(NA_real_, clusters$n, 2))
  }
  z <- fit$cutpoints
  I <- length(z) + 1
  schur <- binormal_schur(binormal_derivatives(c(fit$a, fit$b, z), fit$categories$controls, fit$categories$cases))
  # The scores of an observation in each category (binormal_derivatives), with
  # the values at the cut-points below (lo) and above (hi), 0 beyond the ends
  p <- binormal_probs(fit$a, fit$b, z)
  phi <- c(0, dnorm(z), 0)
  f <- c(0, dnorm(fit$b * z - fit$a), 0)
  zz <- c(0, z, 0)
  border <- rbind(0, schur$border, 0)
  lo <- 1:I
  hi <- 2:(I + 1)
  controls <- -(border[hi, ] * phi[hi] - border[lo, ] * phi[lo]) / p$controls
  cases <- (cbind(f[lo] - f[hi], f[hi] * zz[hi] - f[lo] * zz[lo]) -
    fit$b * (border[hi, ] * f[hi] - border[lo, ] * f[lo])) / p$cases
  scores <- rbind(controls[clusters$category$controls, , drop = FALSE], cases[clusters$category$cases, , drop = FALSE])
  sums <- rowsum(scores, c(clusters$controls, clusters$cases), reorder = TRUE)
  unname(sums) %*% solve(schur$complement)
}

# binormal_paired_fit() for clustered curves: no bivariate fit, but the robust
# covariance matrix of Toledano and Gatsonis (1996) of the separate fits of
# the two curves, whose clusters are the same independent units: a cluster
# adds the product of its rows of binormal_influence(). Observations missing
# from a curve only lack in its rows. Also returns the factors of the
# covariance matrices of the AUCs (W, with absW for roc_test_contrasts) and of
# the parameters (W.parameters): the variance of a difference can be lost to
# cancellation in the matrices, and is exactly 0 for two identical curves.
binormal_clustered_pair <- function(roc1, roc2, fit1, fit2, warn) {
  fits <- list(fit1, fit2)
  clusters <- lapply(roc_utils_comparable_clusters(list(roc1, roc2)), unique)
  all.clusters <- unique(unlist(clusters))
  influence <- lapply(1:2, function(i) {
    rows <- matrix(0, length(all.clusters), 2)
    # NA where binormal_vcov is, with its warning
    rows[match(clusters[[i]], all.clusters), ] <- if (anyNA(binormal_vcov(fits[[i]], warn))) NA_real_ else binormal_influence(fits[[i]])
    rows
  })
  a <- c(fit1$a, fit2$a)
  b <- c(fit1$b, fit2$b)
  # the delta method, as binormal_var_auc
  gradient <- rbind(f.full(a, b), g.full(a, b))
  W <- do.call(cbind, lapply(1:2, function(i) influence[[i]] %*% gradient[, i]))
  W.parameters <- do.call(cbind, influence)
  list(
    a = a, b = b, auc = pnorm(a / sqrt(1 + b^2)), vcov = crossprod(W), vcov.parameters = crossprod(W.parameters),
    W = W, absW = do.call(cbind, lapply(1:2, function(i) abs(influence[[i]]) %*% abs(gradient[, i]))),
    W.parameters = W.parameters
  )
}

# Whether the information of a and b (the inverse of their
# variance-covariance matrix) is singular: not finite, or its smallest
# eigenvalue is not more than 1e-6 times the other one, the rule of P&M
# (p. 821) for the proper fit (proper_binormal_eigen). The log-likelihood
# is then nearly flat in one direction: the fit can stop anywhere along
# it, and the inverse of the information is not a usable variance.
binormal_singular <- function(info, tolerance = tolerance_singular) {
  if (!all(is.finite(info))) {
    return(TRUE)
  }
  values <- eigen(info, symmetric = TRUE, only.values = TRUE)$values
  values[2] <= tolerance * values[1]
}

roc_utils_no_parameters <- "Parameters are only available for curves smoothed with method=\"binormal\" or \"proper\"."

# The parameters of a curve smoothed by maximum likelihood, for vcov and
# confint(parm = "parameters"): their estimates, the limits of their range, and
# their variance-covariance matrix.
ml_parameters <- function(smooth.roc) {
  if (!is.null(smooth.roc$binormal)) {
    fit <- smooth.roc$binormal
    # b > 0 (binormal_loglik)
    list(estimate = c(a = fit$a, b = fit$b), low = c(-Inf, 0), high = c(Inf, Inf), vcov = binormal_vcov(fit))
  } else if (!is.null(smooth.roc$proper)) {
    proper_binormal_stop_if_clustered(smooth.roc, boot = NULL)
    fit <- smooth.roc$proper
    # da >= 0 and |c| < 1 (proper_binormal_range)
    list(estimate = c(da = fit$da, c = fit$c), low = c(0, -1), high = c(Inf, 1), vcov = proper_binormal_vcov(fit))
  } else {
    stop(roc_utils_no_parameters, call. = FALSE)
  }
}

# NULL for other smoothings, as coef.default
coef.smooth.roc <- function(object, ...) {
  method <- object$smoothing.args$method
  if (identical(method, "binormal")) {
    return(c(a = object$binormal$a, b = object$binormal$b))
  } else if (identical(method, "proper")) {
    return(c(da = object$proper$da, c = object$proper$c))
  }
  NextMethod()
}

vcov.smooth.roc <- function(object, ...) {
  ml_parameters(object)$vcov
}

coef.clustered.smooth.roc <- coef.smooth.roc
vcov.clustered.smooth.roc <- vcov.smooth.roc

ci_parameters_method <- function(method, call = sys.call(-1)) {
  if (!is.null(method) && !isTRUE(pmatch(method, "ml") == 1)) {
    stop(simpleError("The CI of the parameters is only available with method=\"ml\".", call))
  }
}

# Wald CI of the parameters, theta +- z S_theta (D&A pp. 493-494), with
# S_theta from vcov, bounded to the range of the parameter, for ci and
# confint. A one-sided interval extends to the limit of the range. Errors
# are raised with 'call', the call of the caller.
ci_parameters <- function(smooth.roc, conf.level = 0.95, sides = c("two.sided", "lower", "upper"), method = "ml",
                          call = sys.call(-1)) {
  force(call)
  ci_parameters_method(method, call)
  if (!roc_utils_is_single_number(conf.level) || conf.level > 1 || conf.level < 0) {
    stop(simpleError("'conf.level' must be a single number within the interval [0,1].", call))
  }
  sides <- match.arg(sides)
  parameters <- ml_parameters(smooth.roc)
  estimate <- parameters$estimate
  # the probabilities of the bounds and the estimate, as in the other CIs
  # (roc_utils_ci_quantile)
  tail <- roc_utils_ci_tail(conf.level, sides)
  probs <- c(if (sides == "upper") 0 else tail, .5, if (sides == "lower") 1 else 1 - tail)
  ci <- estimate + outer(sqrt(diag(parameters$vcov)), qnorm(probs))
  ci[, 2] <- estimate
  ci <- pmin(pmax(ci, parameters$low), parameters$high)
  # named by quantile() as in the other CIs
  colnames(ci) <- names(quantile(0, probs))
  attr(ci, "conf.level") <- conf.level
  attr(ci, "sides") <- sides
  attr(ci, "method") <- "ml"
  attr(ci, "roc") <- roc_utils_bare_curve(smooth.roc)
  ci
}


# Variance of the AUC of the proper binormal fit (M&P Eq. 36) by the delta
# method (P&M p. 820), from the inverse of the expected information over (da, c, v)
# (the Hessian of expected second derivatives, P&M p. 819). As P&M
# (p. 821), the eigenvector of the smallest eigenvalue is left out of the
# inverse if that eigenvalue is less than 1e-6 times the next one (the
# Moore-Penrose pseudo-inverse): the log-likelihood can be nearly flat in a
# direction that does not change the curve. The derivatives of Eq. 36 are
# central differences (Eq. 36 is computed to machine precision).
# The limit of perfect performance (no maximum: smooth_roc_proper) has an AUC
# of 1, of variance 0 as the empirical curve (DeLong) and its bootstrap.
# At the chance line (AUC 0.5, da = 0 and c = 0, proper_binormal_fit) the
# log-likelihood is "cusp-like" and the variance is unstable (P&M p. 828):
# it is returned with a warning, as PROPROC returns it.
proper_binormal_var_auc <- function(fit) {
  if (is.na(fit$logLik)) {
    return(0)
  }
  chance <- proper_binormal_warn_chance(fit)
  if (!chance && nrow(fit$categories) == 2) {
    # A single point (smooth_roc_proper): the direction left out below is
    # the one along which the curves through the point change their AUC
    warning("The ML variance of a proper curve through a single point is unreliable and can be misleading.", call. = FALSE)
  }
  e <- proper_binormal_eigen(fit)
  if (!chance) {
    proper_binormal_warn_nearly_singular(e)
  }
  h <- tolerance_difference_step
  gradient <- cbind(
    proper_binormal_auc(fit$da + h, fit$c) - proper_binormal_auc(fit$da - h, fit$c),
    proper_binormal_auc(fit$da, fit$c + h) - proper_binormal_auc(fit$da, fit$c - h)
  ) / (2 * h)
  proper_binormal_delta(e, gradient)
}

# Variance by the delta method of functions of da and c, from their
# derivatives 'gradient' (one row each) and the eigen-decomposition of the
# information (proper_binormal_eigen), without the eigenvector left out
# (proper_binormal_var_auc)
proper_binormal_delta <- function(e, gradient) {
  keep <- seq_len(length(e$values) - e$singular)
  colSums(tcrossprod(t(e$vectors[1:2, keep]), gradient)^2 / e$values[keep])
}

# As binormal_rates(), for the proper fit. With the FPF F and the TPF T of
# M&P Eqs. 33-34, functions of theta = (da, c) and of the cut-point v,
# F(v, theta) = FPF defines v at a fixed FPF, hence
#   dTPF / dtheta = dT / dtheta - (dT / dv) / (dF / dv) dF / dtheta
# and the variance is that of the delta method (P&M p. 820). The same
# standard errors as var_fpf_find_tpf_pbm and var_tpf_find_fpf_pbm of the
# Metz ROC library (ROC-kit), checked by running it.
# Where the information is singular, an eigenvector is left out as for the
# AUC (proper_binormal_var_auc), and as ROC-kit does. For the points this can
# leave out a part of the variance that is not negligible: with a warning.
# "sp": mirrored across the negative diagonal, the curve is the PBM with -c,
# and its TPF at the FPF 1 - sensitivity is the specificity.
proper_binormal_rates <- function(fit, of, at) {
  if (is.na(fit$logLik)) { # perfect performance (smooth_roc_proper)
    return(list(z = ifelse(is.na(at), NA, Inf), sd = 0 * at))
  }
  z <- -qnorm(at) # the ends of the curve, (0, 0) and (1, 1)
  inside <- which(at > 0 & at < 1)
  sign <- if (of == "se") 1 else -1
  rates <- proper_binormal_probit_tpf(1 - at[inside], fit$da, sign * fit$c)
  z[inside] <- rates$z
  sd <- 0 * at
  if (nrow(fit$categories) == 2) {
    # The direction left out is the one along which the curves through the
    # point change
    warning("The ML variance of a proper curve through a single point is undefined.", call. = FALSE)
    sd[inside] <- NA
  } else {
    e <- proper_binormal_eigen(fit)
    if (!proper_binormal_warn_chance(fit)) {
      proper_binormal_warn_nearly_singular(e)
      if (e$singular) {
        warning("The ML variance of the sensitivities and specificities can be too small: the log-likelihood of the proper binormal fit is flat in one direction, as when d_a is close to 0.", call. = FALSE)
      }
    }
    gradient <- rates$gradient
    gradient[, 2] <- sign * gradient[, 2]
    sd[inside] <- sqrt(proper_binormal_delta(e, gradient))
  }
  list(z = z, sd = sd)
}

# z = qnorm(TPF) at the false positive fractions fpf, between 0 and 1, and its
# derivatives with respect to da and c (proper_binormal_rates), one row each.
# They are computed from the tail of TPF that is not rounded to 1, and from
# ratios of densities: TPF can be 1 to machine precision, and its density 0,
# far from the ends of the curve.
proper_binormal_probit_tpf <- function(fpf, da, c) {
  v <- proper_binormal_invert(proper_binormal_fpf, fpf, da, c)
  args.f <- proper_binormal_args(v, da, c, 1 - c, -1)
  args.t <- proper_binormal_args(v, da, c, 1 + c, 1)
  A <- args.t$A
  B <- args.t$B
  if (c == 0) {
    z <- A
  } else {
    # TPF and 1 - TPF (proper_binormal_rate)
    lower <- if (c < 0) pnorm(A) + pnorm(B) else pnorm(A) - pnorm(-B)
    upper <- if (c < 0) pnorm(-A) - pnorm(B) else pnorm(-A) + pnorm(-B)
    z <- ifelse(lower <= 0.5, qnorm(pmax(lower, 0)), -qnorm(pmax(upper, 0)))
  }
  # phi(A) / phi(z) and phi(B) / phi(z) of TPF, and phi(A) and phi(B) of FPF
  # over their sum
  t.A <- exp((z^2 - A^2) / 2)
  t.B <- if (c != 0) exp((z^2 - B^2) / 2) else 0
  f.B <- if (c != 0) plogis((args.f$A^2 - args.f$B^2) / 2) else 0
  f.A <- 1 - f.B
  # the derivatives of A and B (proper_binormal_rate_gradient)
  root <- sqrt(1 + c^2)
  derivatives <- function(sign, w.A, w.B) {
    dda <- w.A * sign * root / 2
    dc <- w.A * sign * (da * c / (2 * root) - v)
    if (c != 0) {
      # w.B underflows to 0 as c tends to 0, where dB/dc diverges
      dda <- dda + ifelse(w.B > 0, w.B * root / (2 * c), 0)
      dc <- dc + ifelse(w.B > 0, w.B * (-sign * v - da / (2 * c^2 * root)), 0)
    }
    cbind(dda, dc, deparse.level = 0)
  }
  slope <- (1 + c) / (1 - c) * (t.A + t.B)
  gradient <- derivatives(1, t.A, t.B) - slope * derivatives(-1, f.A, f.B)
  # the ends of the curve to machine precision: no variance
  gradient[is.infinite(z), ] <- 0
  list(z = z, gradient = gradient)
}

# At the chance line (AUC 0.5, da = 0 and c = 0, proper_binormal_fit) the
# log-likelihood has a cusp and the inverse of the information is unstable
# (P&M p. 828): warn, and return whether it is the case
proper_binormal_warn_chance <- function(fit) {
  chance <- fit$da == 0 && fit$c == 0
  if (chance) {
    warning("The ML variance of a proper curve with AUC == 0.5 is unstable and can be misleading.", call. = FALSE)
  }
  chance
}

# Eigen-decomposition of the expected information of the proper fit (P&M
# p. 819), decreasing eigenvalues, and whether it is singular: its smallest
# eigenvalue is less than 1e-6 times the next one (P&M p. 821); or nearly
# singular: not singular, and less than tolerance_nearly_singular times
proper_binormal_eigen <- function(fit) {
  info <- proper_binormal_information(fit$da, fit$c, fit$cutpoints, fit$categories$controls, fit$categories$cases)
  e <- eigen(info, symmetric = TRUE)
  n <- length(e$values)
  e$singular <- e$values[n] < tolerance_singular * e$values[n - 1]
  e$nearly.singular <- !e$singular && e$values[n] < tolerance_nearly_singular * e$values[n - 1]
  e
}

# Where the information is nearly singular (proper_binormal_eigen), the
# nearly flat direction is kept and can dominate the inverse: warn
proper_binormal_warn_nearly_singular <- function(e) {
  if (e$nearly.singular) {
    warning("The ML variance of the proper binormal fit is unreliable: the log-likelihood is nearly flat in one direction.", call. = FALSE)
  }
}

# Variance-covariance matrix of da and c: the (da, c) block of the inverse
# of the expected information, "the inverse of the Hessian matrix after
# iteration stops" (P&M p. 820). Where the information is singular, "the
# variance in d_a estimated by inverting the Hessian is nearly infinite"
# (P&M p. 821): NA, with a warning. The pseudo-inverse of
# proper_binormal_var_auc leaves out that direction, which barely changes
# the AUC but moves da. The limit of perfect performance has no maximum
# (smooth_roc_proper): NA too. At the chance line, when it is not NA, the
# warning of proper_binormal_var_auc.
proper_binormal_vcov <- function(fit) {
  vcov <- matrix(NA_real_, 2, 2)
  if (is.na(fit$logLik)) {
    warning("The variance of the parameters of the proper binormal fit is undefined at the limit of perfect performance.", call. = FALSE)
  } else {
    e <- proper_binormal_eigen(fit)
    if (e$singular && nrow(fit$categories) == 2) {
      # two categories, three parameters (smooth_roc_proper)
      warning("The variance of the parameters of the proper binormal fit is undefined for a curve through a single point.", call. = FALSE)
    } else if (e$singular) {
      # "When the d_a parameter is sufficiently small, it becomes
      # essentially redundant" (P&M p. 820)
      warning("The variance of the parameters of the proper binormal fit is undefined: the log-likelihood is flat in one direction, as when d_a is close to 0.", call. = FALSE)
    } else {
      if (!proper_binormal_warn_chance(fit)) {
        proper_binormal_warn_nearly_singular(e)
      }
      vcov <- (e$vectors %*% (t(e$vectors) / e$values))[1:2, 1:2]
    }
  }
  dimnames(vcov) <- list(c("da", "c"), c("da", "c"))
  vcov
}

# Expected information of the PBM over (da, c, v): for the controls and the
# cases, the sum over the categories of n p' p'^T / p (as for the binormal
# fit, binormal_derivatives), with p the probability of a category (M&P
# Eqs. 24-25), the difference of FPF (or TPF) at its two cut-points.
# FPF and TPF are 1 and 0 at the ends of the range of Eq. 35 for any (da, c).
proper_binormal_information <- function(da, c, v, k, l) {
  range <- proper_binormal_range(da, c)
  groups <- list(list(n = k, slope = 1 - c, sign = -1), list(n = l, slope = 1 + c, sign = 1))
  Reduce(`+`, lapply(groups, function(g) {
    p <- proper_binormal_probs(proper_binormal_args(c(range[1], v, range[2]), da, c, g$slope, g$sign))
    rate <- proper_binormal_rate_gradient(v, da, c, g$slope, g$sign)
    zero <- numeric(ncol(rate))
    gradient <- rbind(zero, rate) - rbind(rate, zero)
    w <- ifelse(p > 0, sum(g$n) / p, 0)
    crossprod(gradient * sqrt(w))
  }))
}

# Derivatives of FPF (slope 1 - c, sign -1) or TPF (slope 1 + c, sign 1),
# Eqs. 33-34, with respect to da, c and the cut-points v, at each cut-point
# (one row each). The rate is Phi(A) + Phi(B) up to the constant H(c) (B
# vanishes for c = 0), with s = da sqrt(1 + c^2), A = -slope v + sign s / 2
# and B = -slope v + s / (2 c) (proper_binormal_args), so that
# d/dx = phi(A) dA/dx + phi(B) dB/dx.
proper_binormal_rate_gradient <- function(v, da, c, slope, sign) {
  args <- proper_binormal_args(v, da, c, slope, sign)
  root <- sqrt(1 + c^2)
  phi.A <- dnorm(args$A)
  dda <- phi.A * sign * root / 2
  dc <- phi.A * sign * (da * c / (2 * root) - v)
  if (c != 0) {
    phi.B <- dnorm(args$B)
    # phi(B) underflows to 0 as c tends to 0, where dB/dc diverges
    dda <- dda + ifelse(phi.B > 0, phi.B * root / (2 * c), 0)
    dc <- dc + ifelse(phi.B > 0, phi.B * (-sign * v - da / (2 * c^2 * root)), 0)
  }
  cbind(dda, dc, diag(proper_binormal_rate_dv(args, c, slope), length(v)), deparse.level = 0)
}
