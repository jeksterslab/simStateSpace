.SSMModel <- function(model,
                      par,
                      mu0,
                      sigma0_l,
                      alpha,
                      beta,
                      psi_l,
                      nu,
                      lambda,
                      theta_l,
                      states,
                      dynamic,
                      ...) {
  # The list that every `<Model>2SSM()` returns:
  # the arguments of `SimSSMFixed()`, the names of the states,
  # the indices of the dynamic states, the model, and its parameters.
  out <- list(
    mu0 = mu0,
    sigma0_l = sigma0_l,
    alpha = alpha,
    beta = beta,
    psi_l = psi_l,
    nu = nu,
    lambda = lambda,
    theta_l = theta_l,
    states = states,
    dynamic = dynamic,
    model = model,
    par = par,
    ...
  )
  class(x = out) <- c(
    model,
    "ssmmodel",
    class(x = out)
  )
  out
}
