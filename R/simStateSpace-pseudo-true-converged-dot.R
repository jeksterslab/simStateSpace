.PseudoTrueConverged <- function(convergence,
                                 discrepancy,
                                 tol = 1e-10,
                                 penalty = 1e10) {
  # Converged when nlminb() returns code 0, or when the minimum
  # discrepancy is below tol: F* is non-negative, so a value at zero
  # is the global minimum (an exact fit), whatever the stopping code.
  # On some platforms nlminb() stops at an exact fit with a nonzero
  # code, because the objective is at its floating-point floor.
  # At the penalty (`.PseudoTrueObjective()`) there is no minimum,
  # whatever the code.
  discrepancy < penalty && (convergence == 0 || discrepancy < tol)
}
