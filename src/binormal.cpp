/* pROC: Tools Receiver operating characteristic (ROC curves) with
   (partial) area under the curve, confidence intervals and comparison.
   Copyright (C) 2026 Xavier Robin

   This program is free software: you can redistribute it and/or modify
   it under the terms of the GNU General Public License as published by
   the Free Software Foundation, either version 3 of the License, or
   (at your option) any later version.

   This program is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
   GNU General Public License for more details.

   You should have received a copy of the GNU General Public License
   along with this program.  If not, see <http://www.gnu.org/licenses/>.
*/

#include <Rcpp.h>
#include <algorithm>
#include <cfloat>
#include <cmath>
using namespace Rcpp;

// The elimination of binormal_tridiagonal_solve (R/binormal.R), with the
// operations of R arithmetic in the same order. Each product is stored
// before it is subtracted, so that the compiler cannot contract them into a
// fused multiply-add, which rounds once instead of twice.
// [[Rcpp::export(rng = false)]]
NumericMatrix binormalTridiagonalSolveCpp(NumericVector tDiag, NumericVector tOff, NumericMatrix y) {
  R_xlen_t n = tDiag.size();
  int p = y.ncol();
  if (y.nrow() != n || (n > 0 && tOff.size() < n - 1)) {
    stop("binormalTridiagonalSolveCpp: sizes do not match");
  }
  NumericMatrix x = clone(y);
  NumericVector d = clone(tDiag);
  volatile double product;
  for (R_xlen_t i = 0; i + 1 < n; i++) {
    double m = tOff[i] / d[i];
    product = m * tOff[i];
    d[i + 1] = d[i + 1] - product;
    for (int j = 0; j < p; j++) {
      product = m * x(i, j);
      x(i + 1, j) = x(i + 1, j) - product;
    }
  }
  if (n > 0) {
    for (int j = 0; j < p; j++) {
      x(n - 1, j) = x(n - 1, j) / d[n - 1];
    }
  }
  for (R_xlen_t i = n - 2; i >= 0; i--) {
    for (int j = 0; j < p; j++) {
      product = tOff[i] * x(i + 1, j);
      x(i, j) = (x(i, j) - product) / d[i];
    }
  }
  return x;
}

// MH&S Eq. 14 at the cut-point t: the derivative of the log-likelihood of
// the dichotomy at t, where kBelow of the nControls controls and lBelow of
// the nCases cases are below t, under the curve (a, b). The hazards are
// computed on the log scale, so that they stay finite in the tails, and a
// count of 0 has no term.
static double binormalCutpointScore(double t, double kBelow, double lBelow, double a, double b, double nControls, double nCases) {
  double score = 0;
  double logDensity = R::dnorm(t, 0.0, 1.0, 1);
  if (kBelow > 0) {
    score += kBelow * std::exp(logDensity - R::pnorm(t, 0.0, 1.0, 1, 1));
  }
  if (nControls - kBelow > 0) {
    score -= (nControls - kBelow) * std::exp(logDensity - R::pnorm(t, 0.0, 1.0, 0, 1));
  }
  double u = b * t - a;
  logDensity = R::dnorm(u, 0.0, 1.0, 1);
  if (lBelow > 0) {
    score += b * lBelow * std::exp(logDensity - R::pnorm(u, 0.0, 1.0, 1, 1));
  }
  if (nCases - lBelow > 0) {
    score -= b * (nCases - lBelow) * std::exp(logDensity - R::pnorm(u, 0.0, 1.0, 0, 1));
  }
  return score;
}

// The root of the decreasing function f between lower and upper, where
// f(lower) > 0 > f(upper), by the procedure zero of Brent (1973, ch. 4,
// sec. 6, p. 58) with t = 0 and macheps = DBL_EPSILON, changed in two ways:
// it stops when the bracket [b, c] cannot be halved, and a step that would
// not land strictly inside the bracket is replaced by a bisection.
template <typename F>
static double brentZero(double lower, double upper, double fLower, double fUpper, F f) {
  double a = lower, fa = fLower, b = upper, fb = fUpper;
  double c = a, fc = fa, d = b - a, e = d;
  for (;;) {
    if (std::fabs(fc) < std::fabs(fb)) {
      a = b;
      b = c;
      c = a;
      fa = fb;
      fb = fc;
      fc = fa;
    }
    double tol = 2 * DBL_EPSILON * std::fabs(b);
    double m = 0.5 * (c - b);
    double mid = b + m;
    if (fb == 0 || !(mid > std::min(b, c) && mid < std::max(b, c))) {
      return b;
    }
    if (std::fabs(e) < tol || std::fabs(fa) <= std::fabs(fb)) {
      d = e = m; // bisection
    } else {
      double p, q, r, s = fb / fa;
      if (a == c) {
        // linear interpolation
        p = 2 * m * s;
        q = 1 - s;
      } else {
        // inverse quadratic interpolation
        q = fa / fc;
        r = fb / fc;
        p = s * (2 * m * q * (q - r) - (b - a) * (r - 1));
        q = (q - 1) * (r - 1) * (s - 1);
      }
      if (p > 0) {
        q = -q;
      } else {
        p = -p;
      }
      s = e;
      e = d;
      if (2 * p < 3 * m * q - std::fabs(tol * q) && p < std::fabs(0.5 * s * q)) {
        d = p / q;
      } else {
        d = e = m;
      }
    }
    double next = b + (std::fabs(d) > tol ? d : (m > 0 ? tol : -tol));
    if (!(next > std::min(b, c) && next < std::max(b, c))) {
      d = e = m;
      next = mid;
    }
    a = b;
    fa = fb;
    b = next;
    fb = f(b);
    if ((fb > 0) == (fc > 0)) {
      c = a;
      fc = fa;
      d = e = b - a;
    }
  }
}

// binormal_start_cutpoints (R/binormal.R)
// [[Rcpp::export(rng = false)]]
NumericVector binormalStartCutpointsCpp(NumericVector kBelow, NumericVector lBelow, double a, double b, double nControls, double nCases) {
  R_xlen_t n = kBelow.size();
  if (lBelow.size() != n) {
    stop("binormalStartCutpointsCpp: sizes do not match");
  }
  NumericVector z(n);
  for (R_xlen_t i = 0; i < n; i++) {
    auto f = [&](double t) { return binormalCutpointScore(t, kBelow[i], lBelow[i], a, b, nControls, nCases); };
    // The roots of the controls' and of the cases' terms alone; either is
    // infinite when its class is all on one side
    double tControls = R::qnorm(kBelow[i] / nControls, 0.0, 1.0, 1, 0);
    double tCases = (R::qnorm(lBelow[i] / nCases, 0.0, 1.0, 1, 0) + a) / b;
    double lower = std::min(tControls, tCases), upper = std::max(tControls, tCases);
    if (!std::isfinite(lower) || !std::isfinite(upper)) {
      // move the infinite end out from the finite one (or from 0), doubling
      // the distance, until f changes sign
      double from = std::isfinite(lower) ? lower : (std::isfinite(upper) ? upper : 0.0);
      if (!std::isfinite(lower)) {
        lower = from;
        for (double h = 1; f(lower) <= 0 && std::isfinite(lower); h *= 2) {
          lower = from - h;
        }
      }
      if (!std::isfinite(upper)) {
        upper = from;
        for (double h = 1; f(upper) >= 0 && std::isfinite(upper); h *= 2) {
          upper = from + h;
        }
      }
    }
    double fLower = f(lower), fUpper = f(upper);
    if (!(fLower > 0)) {
      z[i] = lower;
    } else if (!(fUpper < 0)) {
      z[i] = upper;
    } else {
      z[i] = brentZero(lower, upper, fLower, fUpper, f);
    }
    // The score increases with kBelow and lBelow, so the roots are
    // strictly increasing: two closer than the spacing of doubles, or put
    // out of order by rounding, take neighbouring doubles.
    if (i > 0 && !(z[i] > z[i - 1])) {
      z[i] = std::nextafter(z[i - 1], R_PosInf);
    }
  }
  return z;
}
