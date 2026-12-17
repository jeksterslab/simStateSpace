// -----------------------------------------------------------------------------
// edit .setup/cpp/simStateSpace-exp-mat-dot.cpp
// Ivan Jacob Agaloos Pesigan
// -----------------------------------------------------------------------------

#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]

// [[Rcpp::export(.ExpMat)]]
arma::mat ExpMat(const arma::mat& x) {
  if (x.n_rows != x.n_cols) {
    Rcpp::stop("`x` must be a square matrix.");
  }
  // expmat() throws when Armadillo cannot compute the exponential
  return arma::expmat(x);
}
