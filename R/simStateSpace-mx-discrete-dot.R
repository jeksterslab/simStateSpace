#' Code of the Discrete-Time OpenMx Model
#'
#' One data set for all individuals; the filter starts again
#' on the first row of each.
#'
#' @param data Character string. Name of the data frame.
#' @param p Integer. Number of states.
#'
#' @return Returns a character vector, one element per line.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @examples
#' cat(.MxDiscrete(data = "data", p = 2), sep = "\n")
#'
#' @noRd
.MxDiscrete <- function(data,
                        p) {
  Algebra <- function(expression, name) {
    c(
      "  OpenMx::mxAlgebra(",
      paste0("    expression = ", expression, ","),
      paste0("    name = \"", name, "\""),
      "  ),"
    )
  }
  c(
    "# first is 1 on the first row of each individual, 0 on the others",
    paste0("mx_data <- ", data, "[, observed, drop = FALSE]"),
    paste0("mx_data$first <- as.numeric(!duplicated(", data, "$id))"),
    "mx_model <- OpenMx::mxModel(",
    "  model = \"ssm\",",
    "  mx_matrices,",
    "  OpenMx::mxMatrix(",
    "    type = \"Full\",",
    "    nrow = 1,",
    "    ncol = 1,",
    "    free = FALSE,",
    "    labels = \"data.first\",",
    "    name = \"first\"",
    "  ),",
    "  # the first row of each individual has the initial condition",
    Algebra(expression = "(1 - first[1, 1]) * beta", name = "A"),
    Algebra(
      expression = "first[1, 1] * mu0 + (1 - first[1, 1]) * alpha",
      name = "B"
    ),
    Algebra(
      expression = "first[1, 1] * sigma0 + (1 - first[1, 1]) * psi",
      name = "Q"
    ),
    "  # not used: the first row does not depend on them",
    "  OpenMx::mxMatrix(",
    "    type = \"Zero\",",
    paste0("    nrow = ", p, ","),
    "    ncol = 1,",
    "    name = \"x0\"",
    "  ),",
    "  OpenMx::mxMatrix(",
    "    type = \"Iden\",",
    paste0("    nrow = ", p, ","),
    paste0("    ncol = ", p, ","),
    "    name = \"P0\"",
    "  ),",
    "  OpenMx::mxExpectationStateSpace(",
    "    A = \"A\",",
    "    B = \"B\",",
    "    C = \"lambda\",",
    "    D = \"nu\",",
    "    Q = \"Q\",",
    "    R = \"theta\",",
    "    x0 = \"x0\",",
    "    P0 = \"P0\",",
    "    u = \"u\"",
    "  ),",
    "  OpenMx::mxFitFunctionML(),",
    "  OpenMx::mxData(",
    "    observed = mx_data,",
    "    type = \"raw\"",
    "  )",
    ")"
  )
}
