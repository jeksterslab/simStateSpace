// -----------------------------------------------------------------------------
// edit .setup/cpp/simStateSpace-test-phi-hurwitz.cpp
// Ivan Jacob Agaloos Pesigan
// -----------------------------------------------------------------------------

#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]

//' Test Hurwitz Stability of a Drift Matrix
//'
//' Tests whether a drift matrix is Hurwitz stable.
//'
//' @details
//'   The function returns `TRUE` when
//'   \deqn{
//'     \max_{j} \mathrm{Re} \left( \lambda_{j} \right) < - \epsilon
//'   }
//'   where \eqn{\lambda_{j}} are the eigenvalues
//'   of the drift matrix \eqn{\boldsymbol{\Phi}}
//'   and \eqn{\epsilon} is `eps`.
//'   Setting `eps = 0` gives the usual strict condition.
//'   A small positive `eps` (for example, `1e-12`)
//'   guards against floating-point round-off.
//'
//' @author Ivan Jacob Agaloos Pesigan
//'
//' @inherit SimSSMLinSDEFixed references
//'
//' @return Returns a logical scalar.
//'
//' @param phi Numeric matrix.
//'   The drift matrix (\eqn{\boldsymbol{\Phi}}).
//' @param eps Nonnegative numeric tolerance (default `0.0`).
//'   The test checks that all eigenvalues have real parts below `-eps`.
//'
//' @examples
//' # Unstable example (spectral abscissa >= 0) --------------------------------
//' phi <- matrix(
//'   data = c(
//'     0.10, -0.40,
//'     0.50, 0.20
//'   ),
//'   nrow = 2
//' )
//' TestPhiHurwitz(phi = phi) # FALSE
//'
//' # Stable example (all real parts < 0) --------------------------------------
//' phi <- matrix(
//'   data = c(
//'     -0.50, -0.20,
//'      1.00, -0.30
//'   ),
//'   nrow = 2
//' )
//' TestPhiHurwitz(phi = phi) # TRUE
//' TestPhiHurwitz(phi = phi, eps = 1e-12) # also TRUE with tolerance
//'
//' @family Test Functions
//' @keywords simStateSpace test linsde
//' @export
// [[Rcpp::export]]
bool TestPhiHurwitz(const arma::mat& phi, const double eps = 0.0) {
  arma::cx_vec ev = arma::eig_gen(phi);
  return arma::all(arma::real(ev) < -eps);
}
