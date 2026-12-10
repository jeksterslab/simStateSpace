#' Code of the Continuous-Time OpenMx Model
#'
#' One group per individual, with the matrices of the parent model.
#'
#' @param data Character string. Name of the data frame.
#'
#' @return Returns a character vector, one element per line.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @examples
#' cat(.MxContinuous(data = "data"), sep = "\n")
#'
#' @noRd
.MxContinuous <- function(data) {
  c(
    "# one group per individual, with the matrices of the parent model",
    "persons <- split(",
    paste0("  x = ", data, "[, c(observed, \"time\")],"),
    paste0("  f = ", data, "$id"),
    ")",
    "groups <- paste0(\"id_\", seq_along(persons))",
    "mx_groups <- lapply(",
    "  X = seq_along(persons),",
    "  FUN = function(i) {",
    "    person <- persons[[i]]",
    "    # the initial condition is at time 0",
    "    person$time <- person$time - person$time[1]",
    "    OpenMx::mxModel(",
    "      model = groups[i],",
    "      OpenMx::mxMatrix(",
    "        type = \"Full\",",
    "        nrow = 1,",
    "        ncol = 1,",
    "        free = FALSE,",
    "        labels = \"data.time\",",
    "        name = \"t\"",
    "      ),",
    "      OpenMx::mxExpectationStateSpaceContinuousTime(",
    "        A = \"ssm.beta\",",
    "        B = \"ssm.alpha\",",
    "        C = \"ssm.lambda\",",
    "        D = \"ssm.nu\",",
    "        Q = \"ssm.psi\",",
    "        R = \"ssm.theta\",",
    "        x0 = \"ssm.mu0\",",
    "        P0 = \"ssm.sigma0\",",
    "        u = \"ssm.u\",",
    "        t = \"t\"",
    "      ),",
    "      OpenMx::mxFitFunctionML(),",
    "      OpenMx::mxData(",
    "        observed = person,",
    "        type = \"raw\"",
    "      )",
    "    )",
    "  }",
    ")",
    "mx_model <- OpenMx::mxModel(",
    "  model = \"ssm\",",
    "  mx_matrices,",
    "  mx_groups,",
    "  OpenMx::mxFitFunctionMultigroup(groups = groups)",
    ")"
  )
}
