# simStateSpace 1.3.0

## Minor

* **Changed data for `type` 1 and 2:** the covariate effect on the latent variables now starts at the second occasion, so the mean of the initial latent variables is `mu0` (it was `mu0 + gamma %*% x[, 1]`). The covariate effect in the measurement model (`kappa`) still applies at every occasion. In the growth, LCS, LCM-SR, and RI-CLPM simulators, covariates no longer shift the initial values.
* **Changed meaning of `gamma` in the OU and linear SDE simulators:** covariates now enter the drift and are held constant over each interval (a zero-order hold, as in OpenMx and dynr), so `gamma` is an effect per unit of time; before, `gamma %*% x` was added to the latent variables at each occasion, whatever the interval. Data for `type = 0` are unchanged.
* The package is now under the MIT license (was GPL (>= 3)).
* Requires R >= 4.3.0: on Windows, R 4.2 cannot link the matrix logarithm used by `LogMat()` and `SSM2LinSDE()`.
* `Suggests` adds lavaan and OpenMx, which the tests of `SSM2Lavaan()`, `SSM2OpenMx()`, and `SSMPseudoTrue()` use, and drops expm, which nothing uses; the tests skip when a package is not installed.
* The tests of `SSM2Dynr()` that fit models run only when dynr and GSL are installed. dynr stays in `Suggests`, with `SystemRequirements: GNU GSL (>= 2.5)`, since dynr needs GSL to install and to compile its models.
* `as.data.frame()` and `as.matrix()` count the individuals and measurement occasions from each individual's data instead of from every row, so the long and wide formats are faster for large data; the output is the same as before.
* Documentation: the README and the landing vignette have an Example (`SimSSMVARFixed()`) and an Other Features table; the steady-state moment and intercept functions, `SimMVN()`, the `Test*()` functions, and the `Sim*IVary()` functions have Details with the model equations and a Value section; help pages are grouped by model (`@family`), cite the model sources, and have sectioned examples.
* The model vignettes (on the package website) compare the estimates of OpenMx, dynr, and other methods on each simulated data set, with path and state space diagrams.
* `SimBetaN()`, `SimPhiN()`, `SimBetaNCovariate()`, and `SimPhiNCovariate()` return the attribute `draws`, the number of draws made for each accepted matrix; `SimBetaN2()` and `SimPhiN2()` return the attribute `projected`, `TRUE` where the projection changed the draw. The same seed gives the same matrices as before.
* Added `RealizedMoments()` for the realized means, covariance matrix, Monte Carlo standard errors, and rejection or projection rate of screened person-specific matrices, so that simulation studies can report their true values on the realized scale.
* `SimSSMLinSDEFixed()`, `SimSSMLinSDEIVary()`, `SimSSMOUFixed()`, and `SimSSMOUIVary()` accept irregular intervals: `delta_t` can be a vector of `time - 1` intervals (the same for every person) or a list of `n` such vectors (person-specific intervals). Each interval is discretized exactly, once per distinct interval and parameter set. A single `delta_t` gives the same data as before.
* Added `ScheduleRandom()` (jittered grid), `ScheduleExp()` (exponential intervals), and `ScheduleBurst()` (measurement bursts of daily prompts within a waking window) for observation times and intervals, and `SimMissing()` for measurement schedules on a grid, dropout, missingness at random on the previous observed values, and missingness completely at random. The vignette "Irregular Intervals, Missingness, and Measurement Bursts" shows them.
* Added translators that return the state space form of common panel and longitudinal models, ready for `SimSSMFixed()` and `SimSSMIVary()`: `CLPM2SSM()` (cross-lagged panel model), `RICLPM2SSM()` (random intercept CLPM), `STARTS2SSM()` (stable trait, autoregressive trait, and state model), `LCS2SSM()` (latent and dual change score models), `LCMSR2SSM()` (latent curve model with structured residuals), `GCLM2SSM()` (random intercepts with a VARMA(1,1) within-person process, the stationary core of the general cross-lagged model), and `CTPanel2SSM()` (traits plus an Ornstein-Uhlenbeck within-person process with measurement error; also returns the continuous-time form for `SimSSMLinSDEFixed()` with irregular intervals). Each takes any number of variables, starts the dynamic states at their stationary distribution unless given otherwise, and returns the states' names and which states carry the lagged effects (class `ssmmodel`, with a `print()` method).
* Added `SimSSMRICLPM()`, `SimSSMLCS()`, and `SimSSMLCMSR()`, which simulate from the translators. The model vignettes (RI-CLPM, STARTS, LCS, LCM-SR) build their matrices with the translators too.
* Added `SSMMomentsWide()` for the exact implied wide-format means and covariances of the observed variables over a number of occasions (with irregular intervals for continuous-time models), `SSMPulse()` for the effect of a one-time shift in each variable's dynamic state on each observed variable a number of occasions later, and `SSMPseudoTrue()` for pseudo-true values: a translator's model fitted by maximum likelihood to the exact moments of another model, with the pulse-response mismatch, the population RMSEA, and the power of the likelihood ratio test at a given sample size.
* `SSMPseudoTrue()` reports `converged = TRUE` for an exact fit (a minimum discrepancy below `1e-10`) whatever the stopping code of `nlminb()`, which on some platforms (macOS) stops at an exact fit with a nonzero code.
* Added `SSM2Lavaan()`, `SSM2OpenMx()`, and `SSM2Dynr()`, which write the R code that fits a model, with the model's values as starting values and the translator's parameter names as labels. The three share one API: the arguments `x` (a translator's result or a list of the arguments of `SimSSMFixed()`), `data` (the name of the data frame in the code), and `fixed` (the matrices of a list held at their values), and code that creates `model` and fits it to `fit`. `SSM2Lavaan()` fits wide-format data by full information maximum likelihood and has the arguments `time`, `first`, and `psi_equal` (with `psi_equal = FALSE`, the process noise covariance matrix is free on every occasion); for a list it unrolls the state space model over `time` occasions. `SSM2OpenMx()` and `SSM2Dynr()` fit long-format data and also take continuous-time models (`CTPanel2SSM()` and lists of the arguments of `SimSSMLinSDEFixed()`); for the general cross-lagged model, `SSM2Dynr()` estimates the Cholesky factor `psi_l` and computes `psi`. The packages are not needed to write the code.
* `as.data.frame()` and `as.matrix()` with `burnin` drop each person's first occasions when the occasions differ across persons, and `plot()` handles missing values.
* Added `ExpMat()` and `LogMat()` for matrix exponentials and real principal matrix logarithms, and `CompanionMat()` for VAR block companion matrices.
* Added `CTVAR2SSM()` for exact sampling of higher-order derivative states and `SSM2LinSDE()` for continuous-time recovery using the principal matrix logarithm, with checks for uniquely recoverable intercepts and positive-semidefinite diffusion.
* Updated `LinSDE2SSM()` to integrate intercepts and diffusion with block matrix exponentials, supporting singular drifts and semidefinite noise. Covariance integration uses interval subdivision to avoid overflow for strongly decaying drifts.
* Added `LinSDECovDeltaT()` for the process noise covariance accumulated over a sampling interval in the linear SDE model.
* `LinSDE2SSM()`: `delta_t` now defaults to 1.
* `SSM2LinSDE()` rejects a singular `beta` (non-finite matrix logarithm) and has a separate tolerance, `tol_psi_l`, for checking that `psi_l` is lower triangular; `tol` now applies only to the imaginary part of the matrix logarithm.
* Semidefinite noise covariances are factored with an eigendecomposition, so `LinSDE2SSM()` and `SSM2LinSDE()` no longer reject rank-deficient covariances because of rounding error.
* Added input validation to the linear SDE mean, covariance, and intercept functions and expanded transformation tests with analytic reference cases.
* Fixed `SSMInterceptY()` and `LinSDEInterceptY()`, which returned `mean_y + lambda %*% mean_eta` instead of `mean_y - lambda %*% mean_eta` (since 1.2.15).
* Replaced the Monte Carlo and smoke tests with exact references: the simulators are checked against a plain R state space recursion, and the moment functions against their defining equations.
* Fixed `SimSSMLinSDEIVary()` and `SimSSMOUIVary()` failing for singular drifts, semidefinite diffusion, and undamped oscillators: they now discretize with `LinSDE2SSM()`, once per distinct parameter set.
* All `Sim*` functions now share one simulation kernel and one set of input checks, with informative errors for invalid dimensions, non-finite values, and missing covariates. With `type = 0`, the same seed gives the same data as before; `type` 1 and 2 changed (first two items).
* `as.data.frame()` with `long = FALSE` (wide format) is faster for balanced data; the columns are the same as before.
* Help pages of `SimSSMFixed()`, `SimSSMIVary()`, `SimSSMLinGrowth()`, and the functions that inherit their arguments write the mean vector and covariance matrix of the initial condition as mu_0 and Sigma_0 (was mu_{eta | 0} and Sigma_{eta | 0}), as the vignettes do.
* The `Sim*` functions stop with an error when a required parameter is `NULL` or empty. Before, `beta = NULL` ended the R session and `nu = NULL` silently dropped the measurement model.
* `as.data.frame()` and `as.matrix()` with `long = FALSE` (wide format) now use `burnin` and `reset_time`, which they ignored.
* `SSM2Lavaan()` writes fixed covariances that are not zero; before, it left them out, so the model fixed them at zero.
* `SSMPseudoTrue()` stops when the covariance matrix implied by the generating model is not positive definite, and never reports `converged = TRUE` when the fitted model has no finite discrepancy.
* `SimSSMLinSDEFixed()` and `SimSSMOUFixed()` store the user's call and the arguments as given in `call` and `args`, the same for equal and irregular intervals; before, with equal intervals, `args` held the parameters as separate numbers (`phi1`, `phi2`, ...) and the discretized matrices. `SimSSMOUIVary()` stores `mu` under its own name (was `iota`). The data are unchanged.
* `SSMMeanEta()`, `SSMCovEta()`, `LinSDEMeanEta()`, and `LinSDECovEta()` stop when the system is not stable, since it has no steady state; before, they returned impossible values, such as negative variances.
* The steady-state moment and intercept functions, `SimMVN()` and the functions based on it, the `Sim*N()` generators of random matrices, `ProjectToStability()`, `ProjectToHurwitz()`, `SpectralRadius()`, `SpectralAbscissa()`, the `Test*()` functions, and `ExpMat()` check their arguments and name the one that is not valid. Valid arguments give the same results and draws as before.
* `as.data.frame()` and `as.matrix()` in long format no longer fail when one row is left after `burnin`.
* Covariance matrices that are not positive definite are factored relative to each variance: small variances are kept (variances below about `1e-8` became zero), and a zero variance with nonzero covariances is an error.
* `SSM2Lavaan()`, `SSM2OpenMx()`, and `SSM2Dynr()` stop for matrices with the wrong shape, for a list with covariates (the code cannot fit them), for a `data` name that the code assigns (for example, `"model"`), and for a general cross-lagged model whose `sigma0_dyn_l` gives the first shock a covariance matrix other than `psi`.
* `SimMissing()` stops when `dropout` or `keep` has the wrong length; both were recycled.
* `SSMPulse()` and `SSMPseudoTrue()` with `std = TRUE` stop when a dynamic state has zero variance.
* `plot()` names the `id` or `time` values that are not in the data and the variables without an observed value.

# simStateSpace 1.2.16

## Patch

* Added the `SimMVN()` function.
* Consolidated the `SimAlphaN()`, `SimIotaN()`, `SimNuN()`, and  `SimMuN()` functions.
* Added the `LinSDEInterceptEta()` and `LinSDEInterceptY()` functions.

# simStateSpace 1.2.15

## Patch

* Added the `SSMInterceptEta()` and `SSMInterceptY()` functions.

# simStateSpace 1.2.14

## Patch

* `CXX_STD = CXX17` in Makevars

# simStateSpace 1.2.13

## Patch

* Added the `SimBetaNCovariate()` and `SimPhiNCovariate()` functions.

# simStateSpace 1.2.12

## Patch

* Added citation to Pesigan, I. J. A., Russell, M. A., & Chow, S.-M. (2025). Inferences and effect sizes for direct, indirect, and total effects in continuous-time mediation models. *Psychological Methods*. https://doi.org/10.1037/met0000779.

# simStateSpace 1.2.11

## Patch

* Added the `SimAlphaN()`, `SimIotaN()`, and  `SimNuN()` functions.
* Added the `LinSDECovEta()`, `LinSDECovY()`, `LinSDEMeanEta()` and `LinSDEMeanY()` functions. Removed the `LinSDECov()` and `LinSDEMean()` functions.
* Added the `SSMCovEta()`, `SSMCovY()`, `SSMMeanEta()` and `SSMMeanY()` functions.
* Added the `SimCovN()` and `SimCovDiagN()` functions.
* Added the `SimBetaN2()` and `SimPhiN2()` functions.
* Transition matrices from `SimBetaN()` can now be generated with optional bounds.
* Drift matrices from `SimPhiN()` can now be generated with optional bounds.

# simStateSpace 1.2.10

## Patch

* Make sure the result of `LinSDECov()` is symmetric.

# simStateSpace 1.2.9

## Patch

* Added the `LinSDECov()` and `LinSDEMean()` functions.

# simStateSpace 1.2.8

## Patch

* Moved bootstrap components to a dedicated package, `bootStateSpace`, for better modularity.

# simStateSpace 1.2.7

## Patch

* Added the `PBSSMFixed()`, `PBSSMVARFixed()`, `PBSSMLinSDEFixed()`, and `PBSSMOUFixed()` functions.
* Added `SystemRequirements: GSL (>= 2.6)` in the DESCRIPTION file for the `dynr` package.

# simStateSpace 1.2.3

## Patch

* Replaced `arma::inv` with `arma::solve`.

# simStateSpace 1.2.2

## Patch

* Added the `TestStationarity()`, `TestStability()`, and `TestPhi()` functions.
* Added the `SimBetaN()` and `SimPhiN()` functions.
* The `SimSSMLinSDEIVary()` and `SimSSMOUIVary()` functions can now accept a matrix of zeros for the argument `sigma_l`.
* The `SimSSMLinSDEIVary()` function can now accept a vector of zeros for the argument `iota`.
* The `SimSSMOUIVary()` function can now accept a vector of zeros for the argument `mu`.

# simStateSpace 1.2.1

## Patch

* The `LinSDE2SSM` function can now accept a matrix of zeros for the argument `sigma_l`.
* The `LinSDE2SSM` function can now accept a vector of zeros for the argument `iota`.

# simStateSpace 1.2.0

## Patch

* Added functions to generate linear stochastic differential equation models.

# simStateSpace 1.1.0

## Minor

* Added functions to generate data for models with covariates.
* Added functions to generate data for linear growth curve models.
* Added `print`, `as.data.frame`, `as.matrix`, and `plot` methods.

# simStateSpace 1.0.1

## Patch

* Updates to package documentation.

# simStateSpace 1.0.0

* Initial release.
