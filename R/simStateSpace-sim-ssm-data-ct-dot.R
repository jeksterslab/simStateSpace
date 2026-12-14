.SimSSMDataCT <- function(n,
                          time,
                          delta_t,
                          mu0,
                          sigma0_l,
                          iota,
                          phi,
                          sigma_l,
                          nu = NULL,
                          lambda = NULL,
                          theta_l = NULL,
                          type = 0,
                          x = NULL,
                          gamma = NULL,
                          kappa = NULL,
                          fixed = TRUE,
                          ou = FALSE) {
  # Simulate the linear SDE (or the OU model, `ou = TRUE`, with `iota`
  # holding `mu`) at irregular intervals: each interval is discretized
  # exactly. Parameters as in `.SimSSMData()`; `delta_t` is a vector of
  # `time - 1` intervals, a list of `n` such vectors, or one interval.
  # The callers check the inputs first (`.CheckSimulation()`).
  if (type < 1) {
    gamma <- NULL
  }
  if (type < 2) {
    kappa <- NULL
  }
  par <- list(
    mu0 = mu0,
    sigma0_l = sigma0_l,
    iota = iota,
    phi = phi,
    sigma_l = sigma_l,
    nu = nu,
    lambda = lambda,
    theta_l = theta_l,
    gamma = gamma,
    kappa = kappa
  )
  par <- lapply(
    X = par,
    FUN = function(i) {
      if (is.null(x = i)) {
        list()
      } else if (fixed) {
        list(i)
      } else {
        i
      }
    }
  )
  if (!is.list(x = delta_t)) {
    # a single interval (covariates with equal intervals) repeats
    if (length(x = delta_t) == 1) {
      delta_t <- rep(x = delta_t, times = time - 1)
    }
    delta_t <- list(delta_t)
  }
  .SimSSMKernelCT(
    n = n,
    time = time,
    delta_t = lapply(X = delta_t, FUN = as.numeric),
    mu0 = par$mu0,
    sigma0_l = par$sigma0_l,
    iota = lapply(X = par$iota, FUN = as.numeric),
    phi = par$phi,
    sigma_l = par$sigma_l,
    ou = ou,
    nu = par$nu,
    lambda = par$lambda,
    theta_l = par$theta_l,
    x = if (type > 0) {
      x
    } else {
      list()
    },
    gamma = par$gamma,
    kappa = par$kappa
  )
}
