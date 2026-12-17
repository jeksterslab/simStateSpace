// -----------------------------------------------------------------------------
// edit .setup/cpp/simStateSpace-sim-phi-n-2-dot.cpp
// Ivan Jacob Agaloos Pesigan
// -----------------------------------------------------------------------------

#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]

// [[Rcpp::export(.SimPhiN2)]]
Rcpp::List SimPhiN2(const arma::uword& n, const arma::mat& phi,
                    const arma::mat& vcov_phi_vec_l,
                    const double margin = 1e-3) {
  Rcpp::List output(n);
  Rcpp::LogicalVector projected(n);
  arma::vec phi_vec = arma::vectorise(phi);
  arma::vec phi_vec_i(phi.n_rows * phi.n_cols, arma::fill::none);
  arma::mat phi_i(phi.n_rows, phi.n_cols, arma::fill::none);
  for (arma::uword i = 0; i < n; i++) {
    phi_vec_i =
        phi_vec + (vcov_phi_vec_l * arma::randn(phi.n_rows * phi.n_cols));
    phi_i = arma::reshape(phi_vec_i, phi.n_rows, phi.n_cols);
    arma::mat raw_i = phi_i;
    phi_i = ProjectToHurwitz(phi_i, margin);
    projected[i] = arma::any(arma::vectorise(phi_i != raw_i));
    output[i] = phi_i;
  }
  output.attr("projected") = projected;
  return output;
}
