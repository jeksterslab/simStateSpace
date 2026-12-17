// -----------------------------------------------------------------------------
// edit .setup/cpp/simStateSpace-test-phi-hurwitz-dot.cpp
// Ivan Jacob Agaloos Pesigan
// -----------------------------------------------------------------------------

#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]

// [[Rcpp::export(.TestPhiHurwitz)]]
bool TestPhiHurwitz(const arma::mat& phi, const double eps = 0.0) {
  arma::cx_vec ev = arma::eig_gen(phi);
  return arma::all(arma::real(ev) < -eps);
}
