// -----------------------------------------------------------------------------
// edit .setup/cpp/000-forward-declarations.cpp
// Ivan Jacob Agaloos Pesigan
// -----------------------------------------------------------------------------

#include <RcppArmadillo.h>

#include <vector>
// [[Rcpp::depends(RcppArmadillo)]]

bool TestPhi(const arma::mat& phi, const double margin,
             const double auto_ubound);

bool TestStability(const arma::mat& x, const double margin);

bool TestStationarity(const arma::mat& x, const double margin);

double SpectralRadius(const arma::mat& x);

arma::mat ProjectToStability(const arma::mat& x, const double margin,
                             const double tol);

double SpectralAbscissa(const arma::mat& x);

arma::mat ProjectToHurwitz(const arma::mat& x, const double margin);

Rcpp::List LinSDE2SSM(const arma::vec&, const arma::mat&, const arma::mat&,
                      double);

std::vector<arma::mat> SimSSMSets(const Rcpp::List& x);
