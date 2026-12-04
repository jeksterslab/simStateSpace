.DynamicL <- function(beta,
                      psi_l,
                      sigma0_dyn_l) {
  # Factor of the initial covariance of the dynamic states:
  # `sigma0_dyn_l` when given, else the stationary covariance
  # (requires a stable `beta`).
  p <- nrow(x = beta)
  if (is.null(x = sigma0_dyn_l)) {
    if (SpectralRadius(x = beta) >= 1) {
      stop(
        paste0(
          "The transition matrix of the dynamic states is not stable,",
          " so they have no stationary distribution;",
          " give `sigma0_dyn_l`."
        )
      )
    }
    .CholPSD(
      x = .SSMCovEta(
        beta = beta,
        psi = tcrossprod(x = psi_l)
      )
    )
  } else {
    .CheckModelPar(
      x = sigma0_dyn_l,
      name = "sigma0_dyn_l",
      dim = c(p, p),
      lower = TRUE
    )
  }
}
