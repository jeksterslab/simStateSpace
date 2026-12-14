.LinSDEGamma <- function(gamma,
                         phi,
                         sigma_l,
                         delta_t) {
  # Effect on the state of covariates that enter the drift of the linear SDE
  # and are held constant over an interval of length `delta_t`:
  # int_0^delta_t expm(phi s) ds gamma, one column at a time, as the
  # discrete intercept is computed from `iota`.
  matrix(
    data = vapply(
      X = seq_len(length.out = ncol(x = gamma)),
      FUN = function(j) {
        as.vector(
          x = LinSDE2SSM(
            iota = gamma[, j],
            phi = phi,
            sigma_l = sigma_l,
            delta_t = delta_t
          )$alpha
        )
      },
      FUN.VALUE = numeric(length = nrow(x = gamma))
    ),
    nrow = nrow(x = gamma)
  )
}
