// -----------------------------------------------------------------------------
// edit .setup/cpp/simStateSpace-test-stability-dot.cpp
// Ivan Jacob Agaloos Pesigan
// -----------------------------------------------------------------------------

#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]

// [[Rcpp::export(.TestStability)]]
bool TestStability(const arma::mat& x, const double margin = 0.0) {
  arma::cx_vec eigenvalues = arma::eig_gen(x);
  return arma::all(arma::real(eigenvalues) < margin);
}
