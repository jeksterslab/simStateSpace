// -----------------------------------------------------------------------------
// edit .setup/cpp/simStateSpace-project-to-stability-dot.cpp
// Ivan Jacob Agaloos Pesigan
// -----------------------------------------------------------------------------

#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]

// [[Rcpp::export(.ProjectToStability)]]
arma::mat ProjectToStability(const arma::mat& x, const double margin = 0.98,
                             const double tol = 1e-12) {
  double rho = SpectralRadius(x);
  if (rho < margin) {
    return x;
  }
  double c = margin / (rho + tol);
  return c * x;
}
