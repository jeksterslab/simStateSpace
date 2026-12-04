#' Simulate Data from the Latent Change Score Model
#'
#' This function simulates data from the
#' Latent Change Score Model
#' through its state space form,
#' given by [LCS2SSM()].
#'
#' @details
#'   The function calls [LCS2SSM()],
#'   then simulates as [SimSSMFixed()] does.
#'   The rows of `gamma` follow the states
#'   in the order of the element `states` of [LCS2SSM()].
#'   The result of [LCS2SSM()] is stored in `args$ssm`.
#'
#' @inheritParams LCS2SSM
#' @inheritParams SimSSMFixed
#' @inherit SimSSMFixed return
#'
#' @examples
#' sim <- SimSSMLCS(
#'   n = 5,
#'   time = 6,
#'   mu0 = c(2, 1, 0.5, 0.4),
#'   sigma0_l = t(chol(diag(x = c(1, 1, 0.25, 0.25)))),
#'   b = matrix(data = c(-0.2, 0.2, 0.1, -0.3), nrow = 2),
#'   theta_l = diag(x = sqrt(0.2), nrow = 2)
#' )
#' head(as.data.frame(sim))
#' plot(sim)
#'
#' @family Model Translator Functions
#' @keywords simStateSpace sim translator
#' @export
SimSSMLCS <- function(n,
                      time,
                      mu0,
                      sigma0_l,
                      b,
                      psi_l = NULL,
                      theta_l = NULL,
                      slope = TRUE,
                      type = 0,
                      x = NULL,
                      gamma = NULL,
                      kappa = NULL) {
  ssm <- LCS2SSM(
    mu0 = mu0,
    sigma0_l = sigma0_l,
    b = b,
    psi_l = psi_l,
    theta_l = theta_l,
    slope = slope
  )
  .SimSSMModel(
    ssm = ssm,
    n = n,
    time = time,
    type = type,
    x = x,
    gamma = gamma,
    kappa = kappa,
    call = match.call(),
    fun = "SimSSMLCS"
  )
}
