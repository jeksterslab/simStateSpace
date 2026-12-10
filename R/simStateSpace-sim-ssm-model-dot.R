.SimSSMModel <- function(ssm,
                         n,
                         time,
                         type,
                         x,
                         gamma,
                         kappa,
                         call,
                         fun) {
  # Simulate from a translator's result, as `SimSSMFixed()` does,
  # and record the model.
  covariates <- type > 0
  args <- list(
    n = n,
    time = time,
    mu0 = ssm$mu0,
    sigma0_l = ssm$sigma0_l,
    alpha = ssm$alpha,
    beta = ssm$beta,
    psi_l = ssm$psi_l,
    nu = ssm$nu,
    lambda = ssm$lambda,
    theta_l = ssm$theta_l,
    type = type,
    x = x,
    gamma = gamma,
    kappa = kappa,
    ssm = ssm
  )
  model <- list(
    model = ssm$model,
    covariates = covariates,
    fixed = TRUE,
    vary_i = FALSE
  )
  .CheckSimulation(
    n = n,
    time = time,
    delta_t = 1.0,
    par = list(
      mu0 = ssm$mu0,
      sigma0_l = ssm$sigma0_l,
      alpha = ssm$alpha,
      beta = ssm$beta,
      psi_l = ssm$psi_l,
      nu = ssm$nu,
      lambda = ssm$lambda,
      theta_l = ssm$theta_l
    ),
    type = type,
    types = 0:2,
    x = x,
    gamma = gamma,
    kappa = kappa,
    fixed = TRUE
  )
  data <- .SimSSMData(
    n = n,
    time = time,
    delta_t = 1.0,
    mu0 = ssm$mu0,
    sigma0_l = ssm$sigma0_l,
    alpha = ssm$alpha,
    beta = ssm$beta,
    psi_l = ssm$psi_l,
    nu = ssm$nu,
    lambda = ssm$lambda,
    theta_l = ssm$theta_l,
    type = type,
    x = x,
    gamma = gamma,
    kappa = kappa,
    fixed = TRUE
  )
  out <- list(
    call = call,
    args = args,
    model = model,
    data = data,
    fun = fun
  )
  class(x = out) <- c(
    "simstatespace",
    class(x = out)
  )
  out
}
