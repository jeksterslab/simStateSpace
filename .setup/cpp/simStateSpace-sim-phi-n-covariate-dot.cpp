// -----------------------------------------------------------------------------
// edit .setup/cpp/simStateSpace-sim-phi-n-covariate-dot.cpp
// Ivan Jacob Agaloos Pesigan
// -----------------------------------------------------------------------------

#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]

// [[Rcpp::export(.SimPhiNCovariate)]]
Rcpp::List SimPhiNCovariate(
    const arma::uword& n, const arma::mat& phi0,
    const arma::mat& vcov_phi_vec_l, const arma::mat& phi1, const Rcpp::List& x,
    const double margin = 0.0, const double auto_ubound = 0.0,
    Rcpp::Nullable<Rcpp::NumericMatrix> phi_lbound = R_NilValue,
    Rcpp::Nullable<Rcpp::NumericMatrix> phi_ubound = R_NilValue,
    const bool bound = false, const arma::uword max_iter = 100000) {
  const arma::uword nr = phi0.n_rows, nc = phi0.n_cols;
  const arma::uword p = nr * nc;

  // Bounds & masks
  arma::mat lb, ub;
  arma::umat has_lb_el(nr, nc, arma::fill::zeros);
  arma::umat has_ub_el(nr, nc, arma::fill::zeros);

  const bool has_lb = phi_lbound.isNotNull();
  const bool has_ub = phi_ubound.isNotNull();

  if (has_lb) {
    lb = Rcpp::as<arma::mat>(phi_lbound);
    if (lb.n_rows != nr || lb.n_cols != nc) {
      Rcpp::stop("phi_lbound dims must match phi0.");
    }
    for (arma::uword i = 0; i < nr; ++i) {
      for (arma::uword j = 0; j < nc; ++j) {
        has_lb_el(i, j) = std::isfinite(lb(i, j)) ? 1u : 0u;
      }
    }
  } else {
    lb.set_size(nr, nc);
    lb.fill(0.0);
  }

  if (has_ub) {
    ub = Rcpp::as<arma::mat>(phi_ubound);
    if (ub.n_rows != nr || ub.n_cols != nc) {
      Rcpp::stop("phi_ubound dims must match phi0.");
    }
    for (arma::uword i = 0; i < nr; ++i) {
      for (arma::uword j = 0; j < nc; ++j) {
        has_ub_el(i, j) = std::isfinite(ub(i, j)) ? 1u : 0u;
      }
    }
  } else {
    ub.set_size(nr, nc);
    ub.fill(0.0);
  }

  auto bounds_ok = [&](const arma::mat& x) -> bool {
    if (!bound) {
      return true;
    }
    arma::umat low_violate = (x < lb) % has_lb_el;
    arma::umat high_violate = (x > ub) % has_ub_el;
    return !(arma::any(arma::vectorise(low_violate)) ||
             arma::any(arma::vectorise(high_violate)));
  };

  Rcpp::List output(n);
  Rcpp::IntegerVector draws(n);
  const arma::vec phi_vec = arma::vectorise(phi0);
  arma::vec z(p, arma::fill::none), phi_vec_i(p, arma::fill::none);
  arma::mat phi_i(nr, nc, arma::fill::none);

  for (arma::uword i = 0; i < n; ++i) {
    arma::uword iter = 0;
    arma::vec x_i = x[i];
    for (;;) {
      if (iter++ >= max_iter) {
        Rcpp::stop(
            "SimPhiNCovariate: exceeded max_iter while drawing phi_i (i=%u). "
            "Relax bounds or TestPhi().",
            i + 1);
      }
      z.randn();
      phi_vec_i = phi_vec + (phi1 * x_i) + (vcov_phi_vec_l * z);
      phi_i = arma::reshape(phi_vec_i, nr, nc);

      if (!bounds_ok(phi_i)) {
        continue;
      }

      if (!TestPhi(phi_i, margin, auto_ubound)) {
        continue;
      }

      output[i] = phi_i;
      draws[i] = static_cast<int>(iter);
      break;
    }
  }

  output.attr("draws") = draws;
  return output;
}
