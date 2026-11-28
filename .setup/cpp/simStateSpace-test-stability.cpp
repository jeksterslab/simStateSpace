// -----------------------------------------------------------------------------
// edit .setup/cpp/simStateSpace-test-stability.cpp
// Ivan Jacob Agaloos Pesigan
// -----------------------------------------------------------------------------

#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]

//' Test Stability
//'
//' Tests whether a matrix is stable,
//' that is, whether the real parts of all its eigenvalues are negative.
//'
//' @details
//'   The function returns `TRUE` when
//'   \deqn{
//'     \max_{j} \mathrm{Re} \left( \lambda_{j} \right) < m
//'   }
//'   where \eqn{\lambda_{j}} are the eigenvalues of `x`
//'   and \eqn{m} is `margin`.
//'   For a drift matrix \eqn{\boldsymbol{\Phi}},
//'   a stable matrix gives a stable continuous-time process.
//'
//' @author Ivan Jacob Agaloos Pesigan
//'
//' @inherit SimSSMLinSDEFixed references
//'
//' @return Returns a logical scalar.
//'
//' @param x Numeric matrix.
//' @param margin Numeric scalar specifying the stability threshold
//'   for the real part of the eigenvalues.
//'   The default `0.0` corresponds to the imaginary axis;
//'   values less than `0.0` enforce a stricter stability margin.
//'
//' @examples
//' x <- matrix(
//'   data = c(
//'     -0.357, 0.771, -0.450,
//'     0.0, -0.511, 0.729,
//'     0, 0, -0.693
//'   ),
//'   nrow = 3
//' )
//' TestStability(x)
//'
//' @family Test Functions
//' @keywords simStateSpace test linsde
//' @export
// [[Rcpp::export]]
bool TestStability(const arma::mat& x, const double margin = 0.0) {
  arma::cx_vec eigenvalues = arma::eig_gen(x);
  return arma::all(arma::real(eigenvalues) < margin);
}
