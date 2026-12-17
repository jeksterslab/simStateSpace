// -----------------------------------------------------------------------------
// edit .setup/cpp/simStateSpace-sim-cov-diag-n-dot.cpp
// Ivan Jacob Agaloos Pesigan
// -----------------------------------------------------------------------------

#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]

// [[Rcpp::export(.SimCovDiagN)]]
Rcpp::List SimCovDiagN(const arma::uword& n, const arma::vec& sigma_diag,
                       const arma::mat& vcov_sigma_diag_l) {
  Rcpp::List output(n);
  arma::uword p = sigma_diag.n_rows;
  arma::vec sigma_diag_i(p, arma::fill::none);
  arma::mat sigma_i(p, p, arma::fill::zeros);  // diagonal only
  for (arma::uword i = 0; i < n; i++) {
    // generate data
    sigma_diag_i = sigma_diag + (vcov_sigma_diag_l * arma::randn(p));
    // make positive semi definite
    sigma_diag_i.transform([](double val) { return std::max(val, 1e-8); });
    sigma_i.diag() = sigma_diag_i;
    output[i] = sigma_i;
  }
  return output;
}
