// -----------------------------------------------------------------------------
// edit .setup/cpp/simStateSpace-spectral-radius-dot.cpp
// Ivan Jacob Agaloos Pesigan
// -----------------------------------------------------------------------------

#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]

// [[Rcpp::export(.SpectralRadius)]]
double SpectralRadius(const arma::mat& x) {
  arma::cx_vec ev = arma::eig_gen(x);
  return arma::abs(ev).max();
}
