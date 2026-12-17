// -----------------------------------------------------------------------------
// edit .setup/cpp/simStateSpace-project-to-hurwitz-dot.cpp
// Ivan Jacob Agaloos Pesigan
// -----------------------------------------------------------------------------

#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]

// [[Rcpp::export(.ProjectToHurwitz)]]
arma::mat ProjectToHurwitz(const arma::mat& x, const double margin = 1e-3) {
  arma::mat output = x;
  const double alpha = SpectralAbscissa(output);
  if (alpha >= -margin) {
    output -= (alpha + margin) * arma::eye(output.n_rows, output.n_cols);
  }
  return output;
}
