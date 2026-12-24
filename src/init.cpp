#include <Rcpp.h>

// [[Rcpp::init]]
void forceSymbols(DllInfo *dll) {
  R_forceSymbols(dll, TRUE);
}
