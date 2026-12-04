.TraitDynamic2SSM <- function(model,
                              par,
                              mu,
                              sigma_trait_l,
                              beta_dyn,
                              psi_dyn_l,
                              theta_l,
                              sigma0_dyn_l,
                              prefix,
                              ...) {
  # Stable traits (random intercepts, no dynamics, no noise)
  # plus a block of dynamic states whose first `k` states load on `y`:
  # RI-CLPM, STARTS, GCLM, and the CT panel model.
  k <- length(x = mu)
  q <- nrow(x = beta_dyn)
  sigma_trait_l <- .CheckModelPar(
    x = sigma_trait_l,
    name = "sigma_trait_l",
    dim = c(k, k),
    lower = TRUE
  )
  theta_l <- .ThetaL(
    theta_l = theta_l,
    k = k
  )
  dyn_l <- .DynamicL(
    beta = beta_dyn,
    psi_l = psi_dyn_l,
    sigma0_dyn_l = sigma0_dyn_l
  )
  zero_k <- matrix(data = 0, nrow = k, ncol = k)
  .SSMModel(
    model = model,
    par = par,
    mu0 = c(mu, rep(x = 0, times = q)),
    sigma0_l = .BlockDiag(blocks = list(sigma_trait_l, dyn_l)),
    alpha = rep(x = 0, times = k + q),
    beta = .BlockDiag(blocks = list(diag(x = k), beta_dyn)),
    psi_l = .BlockDiag(blocks = list(zero_k, psi_dyn_l)),
    nu = rep(x = 0, times = k),
    lambda = cbind(
      diag(x = k),
      diag(x = k),
      matrix(data = 0, nrow = k, ncol = q - k)
    ),
    theta_l = theta_l,
    states = c(
      .StateNames(prefix = "trait", k = k),
      .StateNames(prefix = prefix, k = k)
    ),
    dynamic = k + seq_len(length.out = k),
    ...
  )
}
