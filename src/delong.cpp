/* pROC: Tools Receiver operating characteristic (ROC curves) with
   (partial) area under the curve, confidence intervals and comparison.
   Copyright (C) 2016 Xavier Robin, Stefan Siegert <stefan_siegert@gmx.de>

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

bool _cmp(std::pair<int, double> l, std::pair<int, double> r) {
  return l.second < r.second;
}

// [[Rcpp::export(rng = false)]]
List delongPlacementsCpp(List roc) {
  NumericVector cases = roc["cases"];
  NumericVector controls = roc["controls"];
  std::string direction = roc["direction"];
  int m = cases.size();
  int n = controls.size();
  int L = m + n;
  // For direction ">" the data are compared reversed
  bool reversed = direction == ">";

  // X and Y are allocated first: if R cannot allocate them, Z does not exist yet
  NumericVector X(m), Y(n);
  {
    // (index, value) of the cases, then of the controls, sorted by value: Z
    // holds the order indices and order statistics of all the observations
    std::vector< std::pair<int, double> > Z;
    Z.reserve(L);
    for (int i = 0; i < m; i++) {
      Z.push_back(std::pair<int, double>(i, reversed ? -cases[i] : cases[i]));
    }
    Rcpp::checkUserInterrupt();
    for (int j = 0; j < n; j++) {
      Z.push_back(std::pair<int, double>(m + j, reversed ? -controls[j] : controls[j]));
    }
    Rcpp::checkUserInterrupt();

    std::sort(Z.begin(), Z.end(), _cmp);
    Rcpp::checkUserInterrupt();

    // the following calculates the "Delong-placements" X and Y in a single pass
    // over the vector Z, instead of having to double loop over all pairs of
    // (X_i, Y_j). They are written unnormalised where they are returned.
    int mBefore = 0, nBefore = 0; // cases and controls below the current value
    int i = 0;
    while (i < L) {
      if (i % 10000 == 0) Rcpp::checkUserInterrupt();
      // the observations i to last share one value
      int last = i, mdupl = 0, ndupl = 0;
      while (1) {
        if (Z[last].first < m) {
          mdupl++;
        } else {
          ndupl++;
        }
        if (last == L - 1 || Z[last].second != Z[last + 1].second) {
          break;
        }
        last++;
      }
      for (int k = i; k <= last; k++) {
        int j = Z[k].first;
        if (j < m) {
          X[j] = nBefore + ndupl / 2.0;
        } else {
          Y[j - m] = mBefore + mdupl / 2.0;
        }
      }
      nBefore += ndupl;
      mBefore += mdupl;
      i = last + 1;
    }
  }
  Rcpp::checkUserInterrupt();

  double sum = 0.0;
  for (int i = 0; i < m; i++) {
    sum += X[i];
    X[i] = X[i] / n;
  }
  for (int i = 0; i < n; i++) {
    Y[i] = 1.0 - Y[i] / m;
  }

  List ret;
  ret["theta"] = sum / m / n;
  ret["X"] = X;
  ret["Y"] = Y;
  return(ret);
}
