# Changelog

## simStateSpace 1.3.0

### Minor

- **Changed data for `type` 1 and 2:** the covariate effect on the
  latent variables now starts at the second occasion, so the mean of the
  initial latent variables is `mu0` (it was `mu0 + gamma %*% x[, 1]`).
  The covariate effect in the measurement model (`kappa`) still applies
  at every occasion. In the growth, LCS, LCM-SR, and RI-CLPM simulators,
  covariates no longer shift the initial values.
- **Changed meaning of `gamma` in the OU and linear SDE simulators:**
  covariates now enter the drift and are held constant over each
  interval (a zero-order hold, as in OpenMx and dynr), so `gamma` is an
  effect per unit of time; before, `gamma %*% x` was added to the latent
  variables at each occasion, whatever the interval. Data for `type = 0`
  are unchanged.
- The package is now under the MIT license (was GPL (\>= 3)).
- Requires R \>= 4.3.0: on Windows, R 4.2 cannot link the matrix
  logarithm used by
  [`LogMat()`](https://jeksterslab.github.io/simStateSpace/reference/LogMat.md)
  and
  [`SSM2LinSDE()`](https://jeksterslab.github.io/simStateSpace/reference/SSM2LinSDE.md).
- `Suggests` adds lavaan and OpenMx, which the tests of
  [`SSM2Lavaan()`](https://jeksterslab.github.io/simStateSpace/reference/SSM2Lavaan.md),
  [`SSM2OpenMx()`](https://jeksterslab.github.io/simStateSpace/reference/SSM2OpenMx.md),
  and
  [`SSMPseudoTrue()`](https://jeksterslab.github.io/simStateSpace/reference/SSMPseudoTrue.md)
  use, and drops expm, which nothing uses; the tests skip when a package
  is not installed.
- The tests of
  [`SSM2Dynr()`](https://jeksterslab.github.io/simStateSpace/reference/SSM2Dynr.md)
  that fit models run only when dynr and GSL are installed. dynr stays
  in `Suggests`, with `SystemRequirements: GNU GSL (>= 2.5)`, since dynr
  needs GSL to install and to compile its models.
- [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) and
  [`as.matrix()`](https://rdrr.io/r/base/matrix.html) count the
  individuals and measurement occasions from each individual’s data
  instead of from every row, so the long and wide formats are faster for
  large data; the output is the same as before.
- Documentation: the README and the landing vignette have an Example
  ([`SimSSMVARFixed()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMVARFixed.md))
  and an Other Features table; the steady-state moment and intercept
  functions,
  [`SimMVN()`](https://jeksterslab.github.io/simStateSpace/reference/SimMVN.md),
  the `Test*()` functions, and the `Sim*IVary()` functions have Details
  with the model equations and a Value section; help pages are grouped
  by model (`@family`), cite the model sources, and have sectioned
  examples.
- The model vignettes (on the package website) compare the estimates of
  OpenMx, dynr, and other methods on each simulated data set, with path
  and state space diagrams.
- [`SimBetaN()`](https://jeksterslab.github.io/simStateSpace/reference/SimBetaN.md),
  [`SimPhiN()`](https://jeksterslab.github.io/simStateSpace/reference/SimPhiN.md),
  [`SimBetaNCovariate()`](https://jeksterslab.github.io/simStateSpace/reference/SimBetaNCovariate.md),
  and
  [`SimPhiNCovariate()`](https://jeksterslab.github.io/simStateSpace/reference/SimPhiNCovariate.md)
  return the attribute `draws`, the number of draws made for each
  accepted matrix;
  [`SimBetaN2()`](https://jeksterslab.github.io/simStateSpace/reference/SimBetaN2.md)
  and
  [`SimPhiN2()`](https://jeksterslab.github.io/simStateSpace/reference/SimPhiN2.md)
  return the attribute `projected`, `TRUE` where the projection changed
  the draw. The same seed gives the same matrices as before.
- Added
  [`RealizedMoments()`](https://jeksterslab.github.io/simStateSpace/reference/RealizedMoments.md)
  for the realized means, covariance matrix, Monte Carlo standard
  errors, and rejection or projection rate of screened person-specific
  matrices, so that simulation studies can report their true values on
  the realized scale.
- [`SimSSMLinSDEFixed()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMLinSDEFixed.md),
  [`SimSSMLinSDEIVary()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMLinSDEIVary.md),
  [`SimSSMOUFixed()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMOUFixed.md),
  and
  [`SimSSMOUIVary()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMOUIVary.md)
  accept irregular intervals: `delta_t` can be a vector of `time - 1`
  intervals (the same for every person) or a list of `n` such vectors
  (person-specific intervals). Each interval is discretized exactly,
  once per distinct interval and parameter set. A single `delta_t` gives
  the same data as before.
- Added
  [`ScheduleRandom()`](https://jeksterslab.github.io/simStateSpace/reference/ScheduleRandom.md)
  (jittered grid),
  [`ScheduleExp()`](https://jeksterslab.github.io/simStateSpace/reference/ScheduleExp.md)
  (exponential intervals), and
  [`ScheduleBurst()`](https://jeksterslab.github.io/simStateSpace/reference/ScheduleBurst.md)
  (measurement bursts of daily prompts within a waking window) for
  observation times and intervals, and
  [`SimMissing()`](https://jeksterslab.github.io/simStateSpace/reference/SimMissing.md)
  for measurement schedules on a grid, dropout, missingness at random on
  the previous observed values, and missingness completely at random.
  The vignette “Irregular Intervals, Missingness, and Measurement
  Bursts” shows them.
- Added translators that return the state space form of common panel and
  longitudinal models, ready for
  [`SimSSMFixed()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMFixed.md)
  and
  [`SimSSMIVary()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMIVary.md):
  [`CLPM2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/CLPM2SSM.md)
  (cross-lagged panel model),
  [`RICLPM2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/RICLPM2SSM.md)
  (random intercept CLPM),
  [`STARTS2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/STARTS2SSM.md)
  (stable trait, autoregressive trait, and state model),
  [`LCS2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/LCS2SSM.md)
  (latent and dual change score models),
  [`LCMSR2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/LCMSR2SSM.md)
  (latent curve model with structured residuals),
  [`GCLM2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/GCLM2SSM.md)
  (random intercepts with a VARMA(1,1) within-person process, the
  stationary core of the general cross-lagged model), and
  [`CTPanel2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/CTPanel2SSM.md)
  (traits plus an Ornstein-Uhlenbeck within-person process with
  measurement error; also returns the continuous-time form for
  [`SimSSMLinSDEFixed()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMLinSDEFixed.md)
  with irregular intervals). Each takes any number of variables, starts
  the dynamic states at their stationary distribution unless given
  otherwise, and returns the states’ names and which states carry the
  lagged effects (class `ssmmodel`, with a
  [`print()`](https://rdrr.io/r/base/print.html) method).
- Added
  [`SimSSMRICLPM()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMRICLPM.md),
  [`SimSSMLCS()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMLCS.md),
  and
  [`SimSSMLCMSR()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMLCMSR.md),
  which simulate from the translators. The model vignettes (RI-CLPM,
  STARTS, LCS, LCM-SR) build their matrices with the translators too.
- Added
  [`SSMMomentsWide()`](https://jeksterslab.github.io/simStateSpace/reference/SSMMomentsWide.md)
  for the exact implied wide-format means and covariances of the
  observed variables over a number of occasions (with irregular
  intervals for continuous-time models),
  [`SSMPulse()`](https://jeksterslab.github.io/simStateSpace/reference/SSMPulse.md)
  for the effect of a one-time shift in each variable’s dynamic state on
  each observed variable a number of occasions later, and
  [`SSMPseudoTrue()`](https://jeksterslab.github.io/simStateSpace/reference/SSMPseudoTrue.md)
  for pseudo-true values: a translator’s model fitted by maximum
  likelihood to the exact moments of another model, with the
  pulse-response mismatch, the population RMSEA, and the power of the
  likelihood ratio test at a given sample size.
- [`SSMPseudoTrue()`](https://jeksterslab.github.io/simStateSpace/reference/SSMPseudoTrue.md)
  reports `converged = TRUE` for an exact fit (a minimum discrepancy
  below `1e-10`) whatever the stopping code of
  [`nlminb()`](https://rdrr.io/r/stats/nlminb.html), which on some
  platforms (macOS) stops at an exact fit with a nonzero code.
- Added
  [`SSM2Lavaan()`](https://jeksterslab.github.io/simStateSpace/reference/SSM2Lavaan.md),
  [`SSM2OpenMx()`](https://jeksterslab.github.io/simStateSpace/reference/SSM2OpenMx.md),
  and
  [`SSM2Dynr()`](https://jeksterslab.github.io/simStateSpace/reference/SSM2Dynr.md),
  which write the R code that fits a model, with the model’s values as
  starting values and the translator’s parameter names as labels. The
  three share one API: the arguments `x` (a translator’s result or a
  list of the arguments of
  [`SimSSMFixed()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMFixed.md)),
  `data` (the name of the data frame in the code), and `fixed` (the
  matrices of a list held at their values), and code that creates
  `model` and fits it to `fit`.
  [`SSM2Lavaan()`](https://jeksterslab.github.io/simStateSpace/reference/SSM2Lavaan.md)
  fits wide-format data by full information maximum likelihood and has
  the arguments `time`, `first`, and `psi_equal` (with
  `psi_equal = FALSE`, the process noise covariance matrix is free on
  every occasion); for a list it unrolls the state space model over
  `time` occasions.
  [`SSM2OpenMx()`](https://jeksterslab.github.io/simStateSpace/reference/SSM2OpenMx.md)
  and
  [`SSM2Dynr()`](https://jeksterslab.github.io/simStateSpace/reference/SSM2Dynr.md)
  fit long-format data and also take continuous-time models
  ([`CTPanel2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/CTPanel2SSM.md)
  and lists of the arguments of
  [`SimSSMLinSDEFixed()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMLinSDEFixed.md));
  for the general cross-lagged model,
  [`SSM2Dynr()`](https://jeksterslab.github.io/simStateSpace/reference/SSM2Dynr.md)
  estimates the Cholesky factor `psi_l` and computes `psi`. The packages
  are not needed to write the code.
- [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) and
  [`as.matrix()`](https://rdrr.io/r/base/matrix.html) with `burnin` drop
  each person’s first occasions when the occasions differ across
  persons, and [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
  handles missing values.
- Added
  [`ExpMat()`](https://jeksterslab.github.io/simStateSpace/reference/ExpMat.md)
  and
  [`LogMat()`](https://jeksterslab.github.io/simStateSpace/reference/LogMat.md)
  for matrix exponentials and real principal matrix logarithms, and
  [`CompanionMat()`](https://jeksterslab.github.io/simStateSpace/reference/CompanionMat.md)
  for VAR block companion matrices.
- Added
  [`CTVAR2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/CTVAR2SSM.md)
  for exact sampling of higher-order derivative states and
  [`SSM2LinSDE()`](https://jeksterslab.github.io/simStateSpace/reference/SSM2LinSDE.md)
  for continuous-time recovery using the principal matrix logarithm,
  with checks for uniquely recoverable intercepts and
  positive-semidefinite diffusion.
- Updated
  [`LinSDE2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/LinSDE2SSM.md)
  to integrate intercepts and diffusion with block matrix exponentials,
  supporting singular drifts and semidefinite noise. Covariance
  integration uses interval subdivision to avoid overflow for strongly
  decaying drifts.
- Added
  [`LinSDECovDeltaT()`](https://jeksterslab.github.io/simStateSpace/reference/LinSDECovDeltaT.md)
  for the process noise covariance accumulated over a sampling interval
  in the linear SDE model.
- [`LinSDE2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/LinSDE2SSM.md):
  `delta_t` now defaults to 1.
- [`SSM2LinSDE()`](https://jeksterslab.github.io/simStateSpace/reference/SSM2LinSDE.md)
  rejects a singular `beta` (non-finite matrix logarithm) and has a
  separate tolerance, `tol_psi_l`, for checking that `psi_l` is lower
  triangular; `tol` now applies only to the imaginary part of the matrix
  logarithm.
- Semidefinite noise covariances are factored with an
  eigendecomposition, so
  [`LinSDE2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/LinSDE2SSM.md)
  and
  [`SSM2LinSDE()`](https://jeksterslab.github.io/simStateSpace/reference/SSM2LinSDE.md)
  no longer reject rank-deficient covariances because of rounding error.
- Added input validation to the linear SDE mean, covariance, and
  intercept functions and expanded transformation tests with analytic
  reference cases.
- Fixed
  [`SSMInterceptY()`](https://jeksterslab.github.io/simStateSpace/reference/SSMInterceptY.md)
  and
  [`LinSDEInterceptY()`](https://jeksterslab.github.io/simStateSpace/reference/LinSDEInterceptY.md),
  which returned `mean_y + lambda %*% mean_eta` instead of
  `mean_y - lambda %*% mean_eta` (since 1.2.15).
- Replaced the Monte Carlo and smoke tests with exact references: the
  simulators are checked against a plain R state space recursion, and
  the moment functions against their defining equations.
- Fixed
  [`SimSSMLinSDEIVary()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMLinSDEIVary.md)
  and
  [`SimSSMOUIVary()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMOUIVary.md)
  failing for singular drifts, semidefinite diffusion, and undamped
  oscillators: they now discretize with
  [`LinSDE2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/LinSDE2SSM.md),
  once per distinct parameter set.
- All `Sim*` functions now share one simulation kernel and one set of
  input checks, with informative errors for invalid dimensions,
  non-finite values, and missing covariates. With `type = 0`, the same
  seed gives the same data as before; `type` 1 and 2 changed (first two
  items).
- [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) with
  `long = FALSE` (wide format) is faster for balanced data; the columns
  are the same as before.
- Help pages of
  [`SimSSMFixed()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMFixed.md),
  [`SimSSMIVary()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMIVary.md),
  [`SimSSMLinGrowth()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMLinGrowth.md),
  and the functions that inherit their arguments write the mean vector
  and covariance matrix of the initial condition as mu_0 and Sigma_0
  (was mu\_{eta \| 0} and Sigma\_{eta \| 0}), as the vignettes do.
- The `Sim*` functions stop with an error when a required parameter is
  `NULL` or empty. Before, `beta = NULL` ended the R session and
  `nu = NULL` silently dropped the measurement model.
- [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) and
  [`as.matrix()`](https://rdrr.io/r/base/matrix.html) with
  `long = FALSE` (wide format) now use `burnin` and `reset_time`, which
  they ignored.
- [`SSM2Lavaan()`](https://jeksterslab.github.io/simStateSpace/reference/SSM2Lavaan.md)
  writes fixed covariances that are not zero; before, it left them out,
  so the model fixed them at zero.
- [`SSMPseudoTrue()`](https://jeksterslab.github.io/simStateSpace/reference/SSMPseudoTrue.md)
  stops when the covariance matrix implied by the generating model is
  not positive definite, and never reports `converged = TRUE` when the
  fitted model has no finite discrepancy.
- [`SimSSMLinSDEFixed()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMLinSDEFixed.md)
  and
  [`SimSSMOUFixed()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMOUFixed.md)
  store the user’s call and the arguments as given in `call` and `args`,
  the same for equal and irregular intervals; before, with equal
  intervals, `args` held the parameters as separate numbers (`phi1`,
  `phi2`, …) and the discretized matrices.
  [`SimSSMOUIVary()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMOUIVary.md)
  stores `mu` under its own name (was `iota`). The data are unchanged.
- [`SSMMeanEta()`](https://jeksterslab.github.io/simStateSpace/reference/SSMMeanEta.md),
  [`SSMCovEta()`](https://jeksterslab.github.io/simStateSpace/reference/SSMCovEta.md),
  [`LinSDEMeanEta()`](https://jeksterslab.github.io/simStateSpace/reference/LinSDEMeanEta.md),
  and
  [`LinSDECovEta()`](https://jeksterslab.github.io/simStateSpace/reference/LinSDECovEta.md)
  stop when the system is not stable, since it has no steady state;
  before, they returned impossible values, such as negative variances.
- The steady-state moment and intercept functions,
  [`SimMVN()`](https://jeksterslab.github.io/simStateSpace/reference/SimMVN.md)
  and the functions based on it, the `Sim*N()` generators of random
  matrices,
  [`ProjectToStability()`](https://jeksterslab.github.io/simStateSpace/reference/ProjectToStability.md),
  [`ProjectToHurwitz()`](https://jeksterslab.github.io/simStateSpace/reference/ProjectToHurwitz.md),
  [`SpectralRadius()`](https://jeksterslab.github.io/simStateSpace/reference/SpectralRadius.md),
  [`SpectralAbscissa()`](https://jeksterslab.github.io/simStateSpace/reference/SpectralAbscissa.md),
  the `Test*()` functions, and
  [`ExpMat()`](https://jeksterslab.github.io/simStateSpace/reference/ExpMat.md)
  check their arguments and name the one that is not valid. Valid
  arguments give the same results and draws as before.
- [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) and
  [`as.matrix()`](https://rdrr.io/r/base/matrix.html) in long format no
  longer fail when one row is left after `burnin`.
- Covariance matrices that are not positive definite are factored
  relative to each variance: small variances are kept (variances below
  about `1e-8` became zero), and a zero variance with nonzero
  covariances is an error.
- [`SSM2Lavaan()`](https://jeksterslab.github.io/simStateSpace/reference/SSM2Lavaan.md),
  [`SSM2OpenMx()`](https://jeksterslab.github.io/simStateSpace/reference/SSM2OpenMx.md),
  and
  [`SSM2Dynr()`](https://jeksterslab.github.io/simStateSpace/reference/SSM2Dynr.md)
  stop for matrices with the wrong shape, for a list with covariates
  (the code cannot fit them), for a `data` name that the code assigns
  (for example, `"model"`), and for a general cross-lagged model whose
  `sigma0_dyn_l` gives the first shock a covariance matrix other than
  `psi`.
- [`SimMissing()`](https://jeksterslab.github.io/simStateSpace/reference/SimMissing.md)
  stops when `dropout` or `keep` has the wrong length; both were
  recycled.
- [`SSMPulse()`](https://jeksterslab.github.io/simStateSpace/reference/SSMPulse.md)
  and
  [`SSMPseudoTrue()`](https://jeksterslab.github.io/simStateSpace/reference/SSMPseudoTrue.md)
  with `std = TRUE` stop when a dynamic state has zero variance.
- [`plot()`](https://rdrr.io/r/graphics/plot.default.html) names the
  `id` or `time` values that are not in the data and the variables
  without an observed value.

## simStateSpace 1.2.16

CRAN release: 2026-03-25

### Patch

- Added the
  [`SimMVN()`](https://jeksterslab.github.io/simStateSpace/reference/SimMVN.md)
  function.
- Consolidated the
  [`SimAlphaN()`](https://jeksterslab.github.io/simStateSpace/reference/SimAlphaN.md),
  [`SimIotaN()`](https://jeksterslab.github.io/simStateSpace/reference/SimIotaN.md),
  [`SimNuN()`](https://jeksterslab.github.io/simStateSpace/reference/SimNuN.md),
  and
  [`SimMuN()`](https://jeksterslab.github.io/simStateSpace/reference/SimMuN.md)
  functions.
- Added the
  [`LinSDEInterceptEta()`](https://jeksterslab.github.io/simStateSpace/reference/LinSDEInterceptEta.md)
  and
  [`LinSDEInterceptY()`](https://jeksterslab.github.io/simStateSpace/reference/LinSDEInterceptY.md)
  functions.

## simStateSpace 1.2.15

CRAN release: 2026-02-06

### Patch

- Added the
  [`SSMInterceptEta()`](https://jeksterslab.github.io/simStateSpace/reference/SSMInterceptEta.md)
  and
  [`SSMInterceptY()`](https://jeksterslab.github.io/simStateSpace/reference/SSMInterceptY.md)
  functions.

## simStateSpace 1.2.14

CRAN release: 2026-01-10

### Patch

- `CXX_STD = CXX17` in Makevars

## simStateSpace 1.2.13

### Patch

- Added the
  [`SimBetaNCovariate()`](https://jeksterslab.github.io/simStateSpace/reference/SimBetaNCovariate.md)
  and
  [`SimPhiNCovariate()`](https://jeksterslab.github.io/simStateSpace/reference/SimPhiNCovariate.md)
  functions.

## simStateSpace 1.2.12

CRAN release: 2025-10-10

### Patch

- Added citation to Pesigan, I. J. A., Russell, M. A., & Chow, S.-M.
  (2025). Inferences and effect sizes for direct, indirect, and total
  effects in continuous-time mediation models. *Psychological Methods*.
  <https://doi.org/10.1037/met0000779>.

## simStateSpace 1.2.11

CRAN release: 2025-09-26

### Patch

- Added the
  [`SimAlphaN()`](https://jeksterslab.github.io/simStateSpace/reference/SimAlphaN.md),
  [`SimIotaN()`](https://jeksterslab.github.io/simStateSpace/reference/SimIotaN.md),
  and
  [`SimNuN()`](https://jeksterslab.github.io/simStateSpace/reference/SimNuN.md)
  functions.
- Added the
  [`LinSDECovEta()`](https://jeksterslab.github.io/simStateSpace/reference/LinSDECovEta.md),
  [`LinSDECovY()`](https://jeksterslab.github.io/simStateSpace/reference/LinSDECovY.md),
  [`LinSDEMeanEta()`](https://jeksterslab.github.io/simStateSpace/reference/LinSDEMeanEta.md)
  and
  [`LinSDEMeanY()`](https://jeksterslab.github.io/simStateSpace/reference/LinSDEMeanY.md)
  functions. Removed the `LinSDECov()` and `LinSDEMean()` functions.
- Added the
  [`SSMCovEta()`](https://jeksterslab.github.io/simStateSpace/reference/SSMCovEta.md),
  [`SSMCovY()`](https://jeksterslab.github.io/simStateSpace/reference/SSMCovY.md),
  [`SSMMeanEta()`](https://jeksterslab.github.io/simStateSpace/reference/SSMMeanEta.md)
  and
  [`SSMMeanY()`](https://jeksterslab.github.io/simStateSpace/reference/SSMMeanY.md)
  functions.
- Added the
  [`SimCovN()`](https://jeksterslab.github.io/simStateSpace/reference/SimCovN.md)
  and
  [`SimCovDiagN()`](https://jeksterslab.github.io/simStateSpace/reference/SimCovDiagN.md)
  functions.
- Added the
  [`SimBetaN2()`](https://jeksterslab.github.io/simStateSpace/reference/SimBetaN2.md)
  and
  [`SimPhiN2()`](https://jeksterslab.github.io/simStateSpace/reference/SimPhiN2.md)
  functions.
- Transition matrices from
  [`SimBetaN()`](https://jeksterslab.github.io/simStateSpace/reference/SimBetaN.md)
  can now be generated with optional bounds.
- Drift matrices from
  [`SimPhiN()`](https://jeksterslab.github.io/simStateSpace/reference/SimPhiN.md)
  can now be generated with optional bounds.

## simStateSpace 1.2.10

CRAN release: 2025-03-30

### Patch

- Make sure the result of `LinSDECov()` is symmetric.

## simStateSpace 1.2.9

CRAN release: 2025-02-14

### Patch

- Added the `LinSDECov()` and `LinSDEMean()` functions.

## simStateSpace 1.2.8

CRAN release: 2025-01-23

### Patch

- Moved bootstrap components to a dedicated package, `bootStateSpace`,
  for better modularity.

## simStateSpace 1.2.7

CRAN release: 2025-01-08

### Patch

- Added the `PBSSMFixed()`, `PBSSMVARFixed()`, `PBSSMLinSDEFixed()`, and
  `PBSSMOUFixed()` functions.
- Added `SystemRequirements: GSL (>= 2.6)` in the DESCRIPTION file for
  the `dynr` package.

## simStateSpace 1.2.3

CRAN release: 2024-11-26

### Patch

- Replaced `arma::inv` with `arma::solve`.

## simStateSpace 1.2.2

CRAN release: 2024-06-21

### Patch

- Added the
  [`TestStationarity()`](https://jeksterslab.github.io/simStateSpace/reference/TestStationarity.md),
  [`TestStability()`](https://jeksterslab.github.io/simStateSpace/reference/TestStability.md),
  and
  [`TestPhi()`](https://jeksterslab.github.io/simStateSpace/reference/TestPhi.md)
  functions.
- Added the
  [`SimBetaN()`](https://jeksterslab.github.io/simStateSpace/reference/SimBetaN.md)
  and
  [`SimPhiN()`](https://jeksterslab.github.io/simStateSpace/reference/SimPhiN.md)
  functions.
- The
  [`SimSSMLinSDEIVary()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMLinSDEIVary.md)
  and
  [`SimSSMOUIVary()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMOUIVary.md)
  functions can now accept a matrix of zeros for the argument `sigma_l`.
- The
  [`SimSSMLinSDEIVary()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMLinSDEIVary.md)
  function can now accept a vector of zeros for the argument `iota`.
- The
  [`SimSSMOUIVary()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMOUIVary.md)
  function can now accept a vector of zeros for the argument `mu`.

## simStateSpace 1.2.1

CRAN release: 2024-05-14

### Patch

- The `LinSDE2SSM` function can now accept a matrix of zeros for the
  argument `sigma_l`.
- The `LinSDE2SSM` function can now accept a vector of zeros for the
  argument `iota`.

## simStateSpace 1.2.0

CRAN release: 2024-02-16

### Patch

- Added functions to generate linear stochastic differential equation
  models.

## simStateSpace 1.1.0

CRAN release: 2024-01-15

### Minor

- Added functions to generate data for models with covariates.
- Added functions to generate data for linear growth curve models.
- Added `print`, `as.data.frame`, `as.matrix`, and `plot` methods.

## simStateSpace 1.0.1

CRAN release: 2023-11-17

### Patch

- Updates to package documentation.

## simStateSpace 1.0.0

- Initial release.
