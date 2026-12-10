.PseudoTrueObjective <- function(theta,
                                 translator,
                                 unpack,
                                 target,
                                 time) {
  # The ML discrepancy of the model at theta (SSMPseudoTrue()); 1e10
  # where the translator stops or the discrepancy is not finite, so that
  # nlminb() steps back.
  ssm <- tryCatch(
    expr = do.call(
      what = translator,
      args = unpack(theta = theta)
    ),
    error = function(e) {
      NULL
    }
  )
  if (is.null(x = ssm)) {
    1e10
  } else {
    implied <- SSMMomentsWide(
      x = ssm,
      time = time
    )
    value <- .MLDiscrepancy(
      mean_s = target$mean,
      cov_s = target$cov,
      mean_m = implied$mean,
      cov_m = implied$cov
    )
    if (is.finite(x = value)) {
      value
    } else {
      1e10
    }
  }
}
