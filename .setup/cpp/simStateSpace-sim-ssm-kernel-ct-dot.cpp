// -----------------------------------------------------------------------------
// edit .setup/cpp/simStateSpace-sim-ssm-kernel-ct-dot.cpp
// Ivan Jacob Agaloos Pesigan
// -----------------------------------------------------------------------------

#include <RcppArmadillo.h>

#include <map>
#include <numeric>
#include <utility>
#include <vector>
// [[Rcpp::depends(RcppArmadillo)]]

// One discretized transition of the linear SDE over one interval.
struct CTStep {
  arma::vec alpha;
  arma::mat beta;
  arma::mat psi_l;
  // integral of expm(phi s) over the interval; only with covariates
  arma::mat h;
};

// Simulation kernel of the linear SDE with irregular intervals.
// `delta_t` is a list of interval vectors of length `time - 1`;
// person i uses element i modulo its length.
// Person i uses `iota`, `phi`, and `sigma_l` at i modulo each list's length;
// the sets repeat with the least common multiple m of the lengths (at most
// n), and person i uses set i modulo m. With `ou = true`, `iota` holds mu
// and the intercept is -phi mu.
// Each interval is discretized exactly (`DiscretizeLinSDE()`),
// with a cache keyed by the parameter set and the interval.
// Covariates enter the drift and are held constant over each interval
// (zero-order hold): x_j drives (t_{j - 1}, t_j], as in OpenMx and dynr.
// The first state has no covariate effect.
// The random numbers are drawn as in `SimSSMKernel()`:
// one block per person, so equal intervals give the same data.
// [[Rcpp::export(.SimSSMKernelCT)]]
Rcpp::List SimSSMKernelCT(const arma::uword n, const arma::uword time,
                          const Rcpp::List& delta_t, const Rcpp::List& mu0,
                          const Rcpp::List& sigma0_l, const Rcpp::List& iota,
                          const Rcpp::List& phi, const Rcpp::List& sigma_l,
                          const bool ou, const Rcpp::List& nu,
                          const Rcpp::List& lambda, const Rcpp::List& theta_l,
                          const Rcpp::List& x, const Rcpp::List& gamma,
                          const Rcpp::List& kappa) {
  const bool latent = nu.size() == 0;
  const bool covariates = gamma.size() > 0;
  const bool covariates_y = kappa.size() > 0;
  const std::vector<arma::mat> mu0_s = SimSSMSets(mu0);
  const std::vector<arma::mat> sigma0_l_s = SimSSMSets(sigma0_l);
  const std::vector<arma::mat> nu_s = SimSSMSets(nu);
  const std::vector<arma::mat> lambda_s = SimSSMSets(lambda);
  const std::vector<arma::mat> theta_l_s = SimSSMSets(theta_l);
  const std::vector<arma::mat> x_s = SimSSMSets(x);
  const std::vector<arma::mat> gamma_s = SimSSMSets(gamma);
  const std::vector<arma::mat> kappa_s = SimSSMSets(kappa);
  std::vector<arma::vec> delta_t_s(delta_t.size());
  for (R_xlen_t d = 0; d < delta_t.size(); ++d) {
    delta_t_s[d] = Rcpp::as<arma::vec>(delta_t[d]);
  }
  arma::uword m = 1;
  for (const arma::uword length : {static_cast<arma::uword>(iota.size()),
                                   static_cast<arma::uword>(phi.size()),
                                   static_cast<arma::uword>(sigma_l.size())}) {
    m = std::lcm(m, length);
    if (m >= n) {
      m = n;
      break;
    }
  }
  std::vector<arma::vec> iota_s(m);
  std::vector<arma::mat> phi_s(m), sigma_l_s(m);
  for (arma::uword s = 0; s < m; ++s) {
    phi_s[s] = Rcpp::as<arma::mat>(phi[s % phi.size()]);
    iota_s[s] = Rcpp::as<arma::vec>(iota[s % iota.size()]);
    if (ou && !iota_s[s].is_zero()) {
      iota_s[s] = -phi_s[s] * iota_s[s];
    }
    sigma_l_s[s] = Rcpp::as<arma::mat>(sigma_l[s % sigma_l.size()]);
  }
  // the cache holds at most `max_cache` steps;
  // it is cleared between persons when full
  const std::size_t max_cache = 10000;
  std::map<std::pair<arma::uword, double>, CTStep> cache;
  const arma::uword p = mu0_s[0].n_elem;
  const arma::uword k = latent ? 0 : nu_s[0].n_elem;
  // padding as in `SimSSMKernel()`: same draws for the same seed
  const arma::uword p2 = p + p % 2;
  const arma::uword k2 = k + k % 2;
  const arma::span state(0, p - 1);
  Rcpp::List output(n);
  std::vector<const CTStep*> steps(time > 1 ? time - 1 : 0);
  for (arma::uword i = 0; i < n; ++i) {
    const arma::uword s = i % m;
    const arma::vec& delta_t_i = delta_t_s[i % delta_t_s.size()];
    if (cache.size() > max_cache) {
      cache.clear();
    }
    for (arma::uword t = 1; t < time; ++t) {
      const std::pair<arma::uword, double> key(s, delta_t_i(t - 1));
      auto found = cache.find(key);
      if (found == cache.end()) {
        CTStep step;
        DiscretizeLinSDE(iota_s[s], phi_s[s], sigma_l_s[s], key.second,
                         step.alpha, step.beta, step.psi_l);
        if (covariates) {
          step.h = IntegratedExponential(phi_s[s], key.second);
        }
        found = cache.emplace(key, step).first;
      }
      steps[t - 1] = &found->second;
    }
    arma::vec time_vec(time);
    time_vec(0) = 0.0;
    for (arma::uword t = 1; t < time; ++t) {
      time_vec(t) = time_vec(t - 1) + delta_t_i(t - 1);
    }
    const arma::mat z = arma::randn(p2 + k2, time);
    arma::mat eta(p, time);
    eta.col(0) = mu0_s[i % mu0_s.size()] +
                 sigma0_l_s[i % sigma0_l_s.size()] * z(state, 0);
    for (arma::uword t = 1; t < time; ++t) {
      eta.col(t) = steps[t - 1]->psi_l * z(state, t) + steps[t - 1]->alpha;
    }
    arma::mat x_i;
    if (covariates) {
      x_i = x_s[i % x_s.size()];
      const arma::mat& gamma_i = gamma_s[i % gamma_s.size()];
      for (arma::uword t = 1; t < time; ++t) {
        eta.col(t) += steps[t - 1]->h * (gamma_i * x_i.col(t));
      }
    }
    for (arma::uword t = 1; t < time; ++t) {
      eta.col(t) += steps[t - 1]->beta * eta.col(t - 1);
    }
    const arma::mat eta_t = eta.t();
    arma::mat y_t;
    if (latent) {
      y_t = eta_t;
    } else {
      y_t = eta_t * lambda_s[i % lambda_s.size()].t() +
            z.rows(p2, p2 + k - 1).t() * theta_l_s[i % theta_l_s.size()].t();
      y_t.each_row() += arma::rowvec(nu_s[i % nu_s.size()].t());
      if (covariates_y) {
        y_t += x_i.t() * kappa_s[i % kappa_s.size()].t();
      }
    }
    arma::vec id(time);
    id.fill(i + 1);
    if (covariates) {
      output[i] = Rcpp::List::create(
          Rcpp::Named("id") = id, Rcpp::Named("time") = time_vec,
          Rcpp::Named("y") = y_t, Rcpp::Named("eta") = eta_t,
          Rcpp::Named("x") = x_i.t());
    } else {
      output[i] = Rcpp::List::create(
          Rcpp::Named("id") = id, Rcpp::Named("time") = time_vec,
          Rcpp::Named("y") = y_t, Rcpp::Named("eta") = eta_t);
    }
  }
  return output;
}
