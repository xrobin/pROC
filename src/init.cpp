#include <Rcpp.h>

// R CMD check asks for forceSymbols = TRUE since R-devel r91138 (2026-12-22).
// Remove this file, and run Rcpp::compileAttributes(), once a released Rcpp
// generates this call: https://github.com/RcppCore/Rcpp/pull/1541
// [[Rcpp::init]]
void forceSymbols(DllInfo *dll) {
  R_forceSymbols(dll, TRUE);
}
