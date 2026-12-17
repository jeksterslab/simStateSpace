// -----------------------------------------------------------------------------
// edit .setup/cpp/simStateSpace-sim-cov-n-dot.cpp
// Ivan Jacob Agaloos Pesigan
// -----------------------------------------------------------------------------

#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]

// [[Rcpp::export(.SimCovN)]]
Rcpp::List SimCovN(const arma::uword& n, const arma::mat& sigma,
                   const arma::mat& vcov_sigma_vech_l) {
  Rcpp::List output(n);
  arma::uword p = sigma.n_rows;
  arma::uword q = p * (p + 1) / 2;
  arma::vec vech(q, arma::fill::none);
  arma::uword idx = 0;
  for (arma::uword j = 0; j < p; ++j) {
    for (arma::uword i = j; i < p; ++i) {
      vech(idx++) = sigma(i, j);
    }
  }
  arma::mat sigma_i(p, p, arma::fill::none);
  arma::vec vech_i(q, arma::fill::none);
  arma::vec eigval;
  arma::mat eigvec;
  for (arma::uword i = 0; i < n; i++) {
    // generate data
    vech_i = vech + (vcov_sigma_vech_l * arma::randn(q));
    // make positive semi definite
    idx = 0;
    for (arma::uword i = 0; i < p; ++i) {
      for (arma::uword j = i; j < p; ++j) {
        sigma_i(i, j) = vech_i(idx);
        sigma_i(j, i) = vech_i(idx);
        idx++;
      }
    }
    arma::eig_sym(eigval, eigvec, sigma_i);
    eigval.transform([](double val) { return std::max(val, 1e-8); });
    sigma_i = eigvec * arma::diagmat(eigval) * eigvec.t();
    output[i] = sigma_i;
  }
  return output;
}
