// -----------------------------------------------------------------------------
// edit .setup/cpp/simStateSpace-spectral-abscissa-dot.cpp
// Ivan Jacob Agaloos Pesigan
// -----------------------------------------------------------------------------

#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]

// [[Rcpp::export(.SpectralAbscissa)]]
double SpectralAbscissa(const arma::mat& x) {
  arma::cx_vec ev = arma::eig_gen(x);
  return arma::max(arma::real(ev));
}
