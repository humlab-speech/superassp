// Test-only bindings for the sasp:: SIMD primitives (simd_utils.hpp).
// Internal; exercised by tests/testthat/test-simd.R to prove the vectorized
// path matches an independent scalar reference within double tolerance.
#include <Rcpp.h>
#include "simd_utils.hpp"


//' @keywords internal
//' @noRd
// [[Rcpp::export]]
double simd_dot_cpp(const Rcpp::NumericVector& a, const Rcpp::NumericVector& b) {
  return sasp::simd_dot(&a[0], &b[0], static_cast<int>(a.size()));
}

//' @keywords internal
//' @noRd
// [[Rcpp::export]]
double simd_energy_cpp(const Rcpp::NumericVector& x) {
  return sasp::simd_energy(&x[0], static_cast<int>(x.size()));
}

//' @keywords internal
//' @noRd
// [[Rcpp::export]]
Rcpp::NumericVector simd_fir_cpp(const Rcpp::NumericVector& x,
                                 const Rcpp::NumericVector& b) {
  Rcpp::NumericVector y(x.size());
  sasp::simd_fir(&x[0], &b[0], &y[0], static_cast<int>(x.size()),
                 static_cast<int>(b.size()));
  return y;
}

//' @keywords internal
//' @noRd
// [[Rcpp::export]]
Rcpp::NumericVector simd_autocorr_cpp(const Rcpp::NumericVector& x, int order) {
  Rcpp::NumericVector r(order + 1);
  sasp::simd_autocorr(&x[0], static_cast<int>(x.size()), order, &r[0]);
  return r;
}
