// -----------------------------------------------------------------------------
// edit .setup/cpp/simStateSpace-sim-beta-n-2-dot.cpp
// Ivan Jacob Agaloos Pesigan
// -----------------------------------------------------------------------------

#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]

// [[Rcpp::export(.SimBetaN2)]]
Rcpp::List SimBetaN2(const arma::uword& n, const arma::mat& beta,
                     const arma::mat& vcov_beta_vec_l,
                     const double margin = 0.98, const double tol = 1e-12) {
  Rcpp::List output(n);
  Rcpp::LogicalVector projected(n);
  arma::vec beta_vec = arma::vectorise(beta);
  arma::vec beta_vec_i(beta.n_rows * beta.n_cols, arma::fill::none);
  arma::mat beta_i(beta.n_rows, beta.n_cols, arma::fill::none);
  for (arma::uword i = 0; i < n; i++) {
    beta_vec_i =
        beta_vec + (vcov_beta_vec_l * arma::randn(beta.n_rows * beta.n_cols));
    beta_i = arma::reshape(beta_vec_i, beta.n_rows, beta.n_cols);
    arma::mat raw_i = beta_i;
    beta_i = ProjectToStability(beta_i, margin, tol);
    projected[i] = arma::any(arma::vectorise(beta_i != raw_i));
    output[i] = beta_i;
  }
  output.attr("projected") = projected;
  return output;
}
