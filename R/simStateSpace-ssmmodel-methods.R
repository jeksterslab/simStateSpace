#' Print Method for an Object of Class `ssmmodel`
#'
#' Prints the model, the states, and the state space parameters
#' of a translator's result (for example [RICLPM2SSM()]).
#'
#' @param x Object of class `ssmmodel`.
#' @param digits Integer indicating the number of decimal places to display.
#' @param ... further arguments.
#' @return Returns `x` invisibly.
#'
#' @examples
#' ssm <- STARTS2SSM(
#'   mu = 3,
#'   sigma_trait_l = sqrt(0.5),
#'   beta = 0.6,
#'   psi_l = sqrt(0.32),
#'   theta_l = sqrt(0.3)
#' )
#' print(ssm)
#'
#' @family Model Translator Functions
#' @keywords methods
#' @export
print.ssmmodel <- function(x,
                           digits = 4,
                           ...) {
  states <- x$states
  observed <- paste0("y_", seq_len(length.out = nrow(x = x$lambda)))
  cat("\nState space form of the model:", x$model, "\n")
  cat("\nStates:", paste(states, collapse = ", "), "\n")
  cat(
    "Dynamic states:",
    paste(states[x$dynamic], collapse = ", "),
    "\n"
  )
  vectors <- list(
    mu0 = states,
    alpha = states,
    nu = observed
  )
  matrices <- list(
    sigma0_l = list(states, states),
    beta = list(states, states),
    psi_l = list(states, states),
    lambda = list(observed, states),
    theta_l = list(observed, observed)
  )
  for (i in c(
    "mu0", "sigma0_l", "alpha", "beta", "psi_l", "nu", "lambda", "theta_l"
  )) {
    value <- x[[i]]
    if (i %in% names(x = vectors)) {
      names(x = value) <- vectors[[i]]
    } else {
      dimnames(x = value) <- matrices[[i]]
    }
    cat("\n", i, "\n", sep = "")
    print(x = round(x = value, digits = digits))
  }
  if (!is.null(x = x$delta_t)) {
    cat("\ndelta_t:", x$delta_t, "\n")
  }
  invisible(x = x)
}
