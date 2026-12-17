// -----------------------------------------------------------------------------
// edit .setup/cpp/simStateSpace-test-phi-dot.cpp
// Ivan Jacob Agaloos Pesigan
// -----------------------------------------------------------------------------

#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]

// [[Rcpp::export(.TestPhi)]]
bool TestPhi(const arma::mat& phi, const double margin = 0.0,
             const double auto_ubound = 0.0) {
  arma::vec phi_diag = phi.diag(0);
  arma::cx_vec eigenvalues_phi = arma::eig_gen(phi);
  return arma::all(arma::real(eigenvalues_phi) < margin) &&
         arma::all(phi_diag <= auto_ubound);
}
