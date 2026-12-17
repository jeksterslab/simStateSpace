// -----------------------------------------------------------------------------
// edit .setup/cpp/simStateSpace-sim-beta-n-covariate-dot.cpp
// Ivan Jacob Agaloos Pesigan
// -----------------------------------------------------------------------------

// [[Rcpp::export(.SimBetaNCovariate)]]
Rcpp::List SimBetaNCovariate(
    const arma::uword& n, const arma::mat& beta0,
    const arma::mat& vcov_beta_vec_l, const arma::mat& beta1,
    const Rcpp::List& x, const double margin = 1.0,
    Rcpp::Nullable<Rcpp::NumericMatrix> beta_lbound = R_NilValue,
    Rcpp::Nullable<Rcpp::NumericMatrix> beta_ubound = R_NilValue,
    const bool bound = false, const arma::uword max_iter = 100000) {
  const arma::uword nr = beta0.n_rows, nc = beta0.n_cols;
  const arma::uword p = nr * nc;

  arma::mat lb, ub;
  arma::umat has_lb_el(nr, nc, arma::fill::zeros);
  arma::umat has_ub_el(nr, nc, arma::fill::zeros);

  const bool has_lb = beta_lbound.isNotNull();
  const bool has_ub = beta_ubound.isNotNull();

  if (has_lb) {
    lb = Rcpp::as<arma::mat>(beta_lbound);
    if (lb.n_rows != nr || lb.n_cols != nc) {
      Rcpp::stop("beta_lbound dims must match beta0.");
    }
    // Build mask: 1 where finite lower bound exists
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
    ub = Rcpp::as<arma::mat>(beta_ubound);
    if (ub.n_rows != nr || ub.n_cols != nc) {
      Rcpp::stop("beta_ubound dims must match beta0.");
    }
    // Build mask: 1 where finite upper bound exists
    for (arma::uword i = 0; i < nr; ++i) {
      for (arma::uword j = 0; j < nc; ++j) {
        has_ub_el(i, j) = std::isfinite(ub(i, j)) ? 1u : 0u;
      }
    }
  } else {
    ub.set_size(nr, nc);
    ub.fill(0.0);
  }

  // Vectorized bounds check with masks; quick-reject
  auto bounds_ok = [&](const arma::mat& x) -> bool {
    if (!bound) {
      return true;
    }
    arma::umat low_violate = (x < lb) % has_lb_el;
    arma::umat high_violate = (x > ub) % has_ub_el;
    return !(arma::any(arma::vectorise(low_violate)) ||
             arma::any(arma::vectorise(high_violate)));
  };

  Rcpp::List out(n);
  Rcpp::IntegerVector draws(n);
  const arma::vec beta_vec = arma::vectorise(beta0);
  arma::vec z(p, arma::fill::none), beta_vec_i(p, arma::fill::none);
  arma::mat beta_i(nr, nc, arma::fill::none);

  for (arma::uword i = 0; i < n; ++i) {
    arma::uword iter = 0;
    arma::vec x_i = x[i];
    for (;;) {
      if (iter++ >= max_iter) {
        Rcpp::stop(
            "SimBetaNCovariate: exceeded max_iter while drawing beta_i (i=%u). "
            "Relax bounds or stationarity.",
            i + 1);
      }
      z.randn();
      beta_vec_i = beta_vec + (beta1 * x_i) + (vcov_beta_vec_l * z);
      beta_i = arma::reshape(beta_vec_i, nr, nc);

      if (!bounds_ok(beta_i)) {
        continue;
      }

      if (!TestStationarity(beta_i, margin)) {
        continue;
      }

      out[i] = beta_i;
      draws[i] = static_cast<int>(iter);
      break;
    }
  }

  out.attr("draws") = draws;
  return out;
}
