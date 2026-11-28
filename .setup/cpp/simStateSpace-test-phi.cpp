// -----------------------------------------------------------------------------
// edit .setup/cpp/simStateSpace-test-phi.cpp
// Ivan Jacob Agaloos Pesigan
// -----------------------------------------------------------------------------

#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]

//' Test the Drift Matrix
//'
//' Tests whether a drift matrix is stable
//' and has nonpositive diagonal elements.
//'
//' @details
//'   The function returns `TRUE` when both conditions hold:
//'   \deqn{
//'     \max_{j} \mathrm{Re} \left( \lambda_{j} \right) < m
//'     \quad
//'     \mathrm{and}
//'     \quad
//'     \phi_{jj} \leq u
//'     \quad
//'     \mathrm{for \ all} \ j
//'   }
//'   where \eqn{\lambda_{j}} are the eigenvalues
//'   and \eqn{\phi_{jj}} the diagonal elements
//'   of the drift matrix \eqn{\boldsymbol{\Phi}},
//'   \eqn{m} is `margin`,
//'   and \eqn{u} is `auto_ubound`.
//'
//' @author Ivan Jacob Agaloos Pesigan
//'
//' @inherit SimSSMLinSDEFixed references
//'
//' @return Returns a logical scalar.
//'
//' @param phi Numeric matrix.
//'   The drift matrix (\eqn{\boldsymbol{\Phi}}).
//' @param margin Numeric scalar specifying the stability threshold
//'   for the real part of the eigenvalues.
//'   The default `0.0` corresponds to the imaginary axis;
//'   values less than `0.0` enforce a stricter stability margin.
//' @param auto_ubound Numeric scalar specifying the upper bound
//'   for the diagonal elements of \eqn{\boldsymbol{\Phi}}.
//'   Default is `0.0`, requiring all diagonal values to be \eqn{\leq 0}.
//'
//' @examples
//' phi <- matrix(
//'   data = c(
//'     -0.357, 0.771, -0.450,
//'     0.0, -0.511, 0.729,
//'     0, 0, -0.693
//'   ),
//'   nrow = 3
//' )
//' TestPhi(phi = phi)
//'
//' @family Test Functions
//' @keywords simStateSpace test linsde
//' @export
// [[Rcpp::export]]
bool TestPhi(const arma::mat& phi, const double margin = 0.0,
             const double auto_ubound = 0.0) {
  arma::vec phi_diag = phi.diag(0);
  arma::cx_vec eigenvalues_phi = arma::eig_gen(phi);
  return arma::all(arma::real(eigenvalues_phi) < margin) &&
         arma::all(phi_diag <= auto_ubound);
}
