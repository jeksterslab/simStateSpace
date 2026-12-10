.MomentsWide <- function(mu0,
                         sigma0,
                         steps,
                         nu,
                         lambda,
                         theta,
                         time) {
  # Wide-format moments of `y` from the moments of the states at the
  # first occasion and a list of `time - 1` steps (`alpha`, `beta`,
  # `psi`); see `SSMMomentsWide()`.
  k <- nrow(x = lambda)
  means <- vector(mode = "list", length = time)
  covs <- vector(mode = "list", length = time)
  means[[1]] <- as.vector(x = mu0)
  covs[[1]] <- sigma0
  for (t in seq_len(length.out = time - 1)) {
    step <- steps[[t]]
    means[[t + 1]] <- as.vector(
      x = step$alpha + step$beta %*% means[[t]]
    )
    covs[[t + 1]] <- step$beta %*% covs[[t]] %*% t(x = step$beta) +
      step$psi
  }
  mean_y <- unlist(
    x = lapply(
      X = means,
      FUN = function(i) {
        as.vector(x = nu + lambda %*% i)
      }
    )
  )
  cov_y <- matrix(data = 0, nrow = k * time, ncol = k * time)
  for (t in seq_len(length.out = time)) {
    idx_t <- (t - 1) * k + seq_len(length.out = k)
    cross <- covs[[t]]
    cov_y[idx_t, idx_t] <- lambda %*% cross %*% t(x = lambda) + theta
    s <- t + 1
    while (s <= time) {
      cross <- steps[[s - 1]]$beta %*% cross
      idx_s <- (s - 1) * k + seq_len(length.out = k)
      block <- lambda %*% cross %*% t(x = lambda)
      cov_y[idx_s, idx_t] <- block
      cov_y[idx_t, idx_s] <- t(x = block)
      s <- s + 1
    }
  }
  cov_y <- (cov_y + t(x = cov_y)) / 2
  varnames <- paste0(
    rep(x = paste0("y", seq_len(length.out = k)), times = time),
    "_",
    rep(x = seq_len(length.out = time), each = k)
  )
  names(x = mean_y) <- varnames
  dimnames(x = cov_y) <- list(varnames, varnames)
  list(
    mean = mean_y,
    cov = cov_y
  )
}
