#' Simulate Data from the Random Intercept Cross-Lagged Panel Model
#'
#' This function simulates data from the
#' Random Intercept Cross-Lagged Panel Model
#' through its state space form,
#' given by [RICLPM2SSM()].
#'
#' @details
#'   The function calls [RICLPM2SSM()],
#'   then simulates as [SimSSMFixed()] does.
#'   The rows of `gamma` follow the states
#'   in the order of the element `states` of [RICLPM2SSM()].
#'   The result of [RICLPM2SSM()] is stored in `args$ssm`.
#'
#' @inheritParams RICLPM2SSM
#' @inheritParams SimSSMFixed
#' @inherit SimSSMFixed return
#'
#' @examples
#' sim <- SimSSMRICLPM(
#'   n = 5,
#'   time = 4,
#'   mu = c(3, 2),
#'   sigma_trait_l = t(chol(matrix(data = c(1, 0.5, 0.5, 1), nrow = 2))),
#'   beta = matrix(data = c(0.50, 0.15, 0.10, 0.40), nrow = 2),
#'   psi_l = t(chol(matrix(data = c(0.5, 0.1, 0.1, 0.5), nrow = 2)))
#' )
#' head(as.data.frame(sim))
#' plot(sim)
#'
#' @family Model Translator Functions
#' @keywords simStateSpace sim translator
#' @export
SimSSMRICLPM <- function(n,
                         time,
                         mu,
                         sigma_trait_l,
                         beta,
                         psi_l,
                         theta_l = NULL,
                         sigma0_dyn_l = NULL,
                         type = 0,
                         x = NULL,
                         gamma = NULL,
                         kappa = NULL) {
  ssm <- RICLPM2SSM(
    mu = mu,
    sigma_trait_l = sigma_trait_l,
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
    fun = "SimSSMRICLPM"
  )
}
