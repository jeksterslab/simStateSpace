#' Simulate Data from the Latent Curve Model with Structured Residuals
#'
#' This function simulates data from the
#' Latent Curve Model with Structured Residuals
#' through its state space form,
#' given by [LCMSR2SSM()].
#'
#' @details
#'   The function calls [LCMSR2SSM()],
#'   then simulates as [SimSSMFixed()] does.
#'   The rows of `gamma` follow the states
#'   in the order of the element `states` of [LCMSR2SSM()].
#'   The result of [LCMSR2SSM()] is stored in `args$ssm`.
#'
#' @inheritParams LCMSR2SSM
#' @inheritParams SimSSMFixed
#' @inherit SimSSMFixed return
#'
#' @examples
#' sim <- SimSSMLCMSR(
#'   n = 5,
#'   time = 5,
#'   mu_growth = c(2, 1, 0.5, 0.3),
#'   sigma_growth_l = t(chol(diag(x = c(1, 1, 0.1, 0.1)))),
#'   beta = matrix(data = c(0.40, 0.10, 0.15, 0.30), nrow = 2),
#'   psi_l = t(chol(matrix(data = c(0.4, 0.1, 0.1, 0.4), nrow = 2)))
#' )
#' head(as.data.frame(sim))
#' plot(sim)
#'
#' @family Model Translator Functions
#' @keywords simStateSpace sim translator
#' @export
SimSSMLCMSR <- function(n,
                        time,
                        mu_growth,
                        sigma_growth_l,
                        beta,
                        psi_l,
                        theta_l = NULL,
                        sigma0_dyn_l = NULL,
                        type = 0,
                        x = NULL,
                        gamma = NULL,
                        kappa = NULL) {
  ssm <- LCMSR2SSM(
    mu_growth = mu_growth,
    sigma_growth_l = sigma_growth_l,
    beta = beta,
    psi_l = psi_l,
    theta_l = theta_l,
    sigma0_dyn_l = sigma0_dyn_l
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
    fun = "SimSSMLCMSR"
  )
}
