// -----------------------------------------------------------------------------
// edit .setup/cpp/simStateSpace-test-stationarity-dot.cpp
// Ivan Jacob Agaloos Pesigan
// -----------------------------------------------------------------------------

#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]

// [[Rcpp::export(.TestStationarity)]]
bool TestStationarity(const arma::mat& x, const double margin = 1.0) {
  arma::cx_vec eigenvalues = arma::eig_gen(x);
  return arma::all(arma::abs(eigenvalues) < margin);
}
