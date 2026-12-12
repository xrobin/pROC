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
