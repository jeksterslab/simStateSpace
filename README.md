simStateSpace
================
Ivan Jacob Agaloos Pesigan

<!-- README.md is generated from .setup/readme/README.Rmd. Please edit that file -->

<!-- badges: start -->
[![DOI](https://zenodo.org/badge/DOI/10.1037/met0000779.svg)](https://doi.org/10.1037/met0000779)
[![CRAN Status](https://www.r-pkg.org/badges/version/simStateSpace)](https://cran.r-project.org/package=simStateSpace)
[![R-Universe Status](https://jeksterslab.r-universe.dev/badges/simStateSpace)](https://jeksterslab.r-universe.dev)
[![pages-build-deployment](https://github.com/jeksterslab/simStateSpace/actions/workflows/pages/pages-build-deployment/badge.svg)](https://github.com/jeksterslab/simStateSpace/actions/workflows/pages/pages-build-deployment)
[![codecov](https://codecov.io/gh/jeksterslab/simStateSpace/branch/main/graph/badge.svg?token=KVLUET3DJ6)](https://codecov.io/gh/jeksterslab/simStateSpace)
[![Make Project (make all)](https://github.com/jeksterslab/simStateSpace/actions/workflows/make-all.yml/badge.svg)](https://github.com/jeksterslab/simStateSpace/actions/workflows/make-all.yml)
[![Make Project](https://github.com/jeksterslab/simStateSpace/actions/workflows/make.yml/badge.svg)](https://github.com/jeksterslab/simStateSpace/actions/workflows/make.yml)
[![R-CMD-check-full](https://github.com/jeksterslab/simStateSpace/actions/workflows/check-full.yml/badge.svg)](https://github.com/jeksterslab/simStateSpace/actions/workflows/check-full.yml)
[![R-CMD-check-oldrel](https://github.com/jeksterslab/simStateSpace/actions/workflows/check-oldrel.yml/badge.svg)](https://github.com/jeksterslab/simStateSpace/actions/workflows/check-oldrel.yml)
[![R-CMD-check-standard](https://github.com/jeksterslab/simStateSpace/actions/workflows/check-standard.yml/badge.svg)](https://github.com/jeksterslab/simStateSpace/actions/workflows/check-standard.yml)
[![Compile LaTeX](https://github.com/jeksterslab/simStateSpace/actions/workflows/latex.yml/badge.svg)](https://github.com/jeksterslab/simStateSpace/actions/workflows/latex.yml)
[![Lint R Package](https://github.com/jeksterslab/simStateSpace/actions/workflows/lint.yml/badge.svg)](https://github.com/jeksterslab/simStateSpace/actions/workflows/lint.yml)
[![Non-ASCII Check](https://github.com/jeksterslab/simStateSpace/actions/workflows/non-ascii-check.yml/badge.svg)](https://github.com/jeksterslab/simStateSpace/actions/workflows/non-ascii-check.yml)
[![Package Website (GitHub Pages)](https://github.com/jeksterslab/simStateSpace/actions/workflows/pkgdown-gh-pages.yml/badge.svg)](https://github.com/jeksterslab/simStateSpace/actions/workflows/pkgdown-gh-pages.yml)
[![rhub 1 (essential)](https://github.com/jeksterslab/simStateSpace/actions/workflows/rhub-1-essential.yml/badge.svg)](https://github.com/jeksterslab/simStateSpace/actions/workflows/rhub-1-essential.yml)
[![rhub 2 (memory)](https://github.com/jeksterslab/simStateSpace/actions/workflows/rhub-2-memory.yml/badge.svg)](https://github.com/jeksterslab/simStateSpace/actions/workflows/rhub-2-memory.yml)
[![rhub 3 (numerics), review only](https://github.com/jeksterslab/simStateSpace/actions/workflows/rhub-3-numerics.yml/badge.svg)](https://github.com/jeksterslab/simStateSpace/actions/workflows/rhub-3-numerics.yml)
[![rhub 4 (compilers), review only](https://github.com/jeksterslab/simStateSpace/actions/workflows/rhub-4-compilers.yml/badge.svg)](https://github.com/jeksterslab/simStateSpace/actions/workflows/rhub-4-compilers.yml)
[![Shell Check](https://github.com/jeksterslab/simStateSpace/actions/workflows/shellcheck.yml/badge.svg)](https://github.com/jeksterslab/simStateSpace/actions/workflows/shellcheck.yml)
[![Source Code](https://github.com/jeksterslab/simStateSpace/actions/workflows/source.yml/badge.svg)](https://github.com/jeksterslab/simStateSpace/actions/workflows/source.yml)
[![R Package Test Coverage](https://github.com/jeksterslab/simStateSpace/actions/workflows/test-coverage.yml/badge.svg)](https://github.com/jeksterslab/simStateSpace/actions/workflows/test-coverage.yml)
<!-- badges: end -->

## Description

Provides a streamlined and user-friendly framework for simulating data
in state space models, particularly when the number of subjects/units
(n) exceeds one, a scenario commonly encountered in social and
behavioral sciences. This package was designed to generate data for the
simulations performed in Pesigan, Russell, and Chow (2025:
<https://doi.org/10.1037/met0000779>).

## Installation

You can install the CRAN release of `simStateSpace` with:

``` r
install.packages("simStateSpace")
```

You can install the development version of `simStateSpace` from
[GitHub](https://github.com/jeksterslab/simStateSpace) with:

``` r
if (!require("pak")) install.packages("pak")
pak::pkg_install("jeksterslab/simStateSpace")
```

## Example

In this example, data are simulated from a first-order vector
autoregressive model with two variables for five individuals measured at
fifty time points, using the `SimSSMVARFixed()` function. The first
variable predicts the second at the next time point, but not the other
way around.

``` r
library(package = "simStateSpace")
```

### Set the model parameters.

``` r
alpha <- c(0, 0)
beta <- matrix(
  data = c(
    0.5, 0.2,
    0.0, 0.4
  ),
  nrow = 2
)
psi <- diag(x = 0.1, nrow = 2)
```

The initial condition is set to the steady-state mean vector and
covariance matrix of the process.

``` r
mu0 <- SSMMeanEta(beta = beta, alpha = alpha)
sigma0 <- SSMCovEta(beta = beta, psi = psi)
```

### Simulate the data.

``` r
set.seed(42)
sim <- SimSSMVARFixed(
  n = 5,
  time = 50,
  mu0 = mu0,
  sigma0_l = t(chol(sigma0)),
  alpha = alpha,
  beta = beta,
  psi_l = t(chol(psi))
)
```

### Convert the data to a data frame (long format).

``` r
data <- as.data.frame(x = sim)
head(data)
#>   id time         y1          y2
#> 1  1    0 -0.1940770  0.26782025
#> 2  1    1  0.6041807  0.16278091
#> 3  1    2  0.4301179 -0.01174823
#> 4  1    3  0.5275478  0.48950009
#> 5  1    4  0.1561974  0.85910238
#> 6  1    5  0.1056374  0.35938559
```

### Plot the data.

``` r
plot(x = sim)
```

<img src="man/figures/vignettes-unnamed-chunk-7-1.png" alt="" width="100%" /><img src="man/figures/vignettes-unnamed-chunk-7-2.png" alt="" width="100%" />

## Screening and Realized Moments

Person-specific transition matrices drawn with `SimBetaN()` are redrawn
until each one is stationary. The screening changes the distribution of
the draws, so the realized moments can differ from the nominal values.
The attribute `draws` records the number of draws made for each accepted
matrix, and `RealizedMoments()` returns the realized means, their Monte
Carlo standard errors, the covariance matrix, and the rejection rate.
`SimBetaN2()` and `SimPhiN2()` project the draws instead, and record the
projected draws in the attribute `projected`.

``` r
set.seed(42)
beta_i <- SimBetaN(
  n = 1000,
  beta = matrix(data = c(0.7, 0.0, 0.0, 0.6), nrow = 2),
  vcov_beta_vec_l = t(chol(0.04 * diag(4)))
)
RealizedMoments(x = beta_i)
#> Realized moments of 1000 matrices
#> 
#> Mean:
#>        [,1]   [,2]
#> [1,] 0.6655 0.0130
#> [2,] 0.0011 0.5868
#> 
#> Monte Carlo standard error of the mean:
#>        [,1]   [,2]
#> [1,] 0.0055 0.0061
#> [2,] 0.0063 0.0058
#> 
#> Variances of the elements (column-major order):
#> [1] 0.0303 0.0401 0.0375 0.0339
#> 
#> Draws: 1121 
#> Rejection rate: 0.1079
```

To report the true values of a simulation study on the realized scale,
draw a large number of matrices (for example, `1e5`) once, with the
settings of the study.

## Other Features

The package provides the following functions, grouped as in the
[reference
index](https://jeksterslab.github.io/simStateSpace/reference/index.html).

| Function | Purpose |
|----|----|
| `SimSSMFixed()`, `SimSSMIVary()` | State space model, with fixed or individual-varying parameters |
| `SimSSMLinGrowth()`, `SimSSMLinGrowthIVary()` | Linear growth curve model |
| `SimSSMVARFixed()`, `SimSSMVARIVary()` | Vector autoregressive model |
| `SimSSMLinSDEFixed()`, `SimSSMLinSDEIVary()` | Linear stochastic differential equation model |
| `SimSSMOUFixed()`, `SimSSMOUIVary()` | Ornstein-Uhlenbeck model |
| `SimBetaN()`, `SimPhiN()`, `SimAlphaN()`, `SimIotaN()`, `SimCovN()`, `SimMVN()`, … | Random parameters that vary across individuals |
| `SSMMeanEta()`, `SSMCovEta()`, `LinSDEMeanEta()`, `LinSDECovEta()`, … | Steady-state means, covariances, and intercepts |
| `LinSDE2SSM()`, `SSM2LinSDE()`, `CTVAR2SSM()`, `ExpMat()`, `LogMat()` | Transformations between continuous-time and discrete-time parameters |
| `CLPM2SSM()`, `RICLPM2SSM()`, `STARTS2SSM()`, `LCS2SSM()`, `LCMSR2SSM()`, `GCLM2SSM()`, `CTPanel2SSM()` | State space form of panel and longitudinal models |
| `SimSSMRICLPM()`, `SimSSMLCS()`, `SimSSMLCMSR()` | Simulation from panel models |
| `ScheduleRandom()`, `ScheduleExp()`, `ScheduleBurst()`, `SimMissing()` | Irregular intervals, measurement bursts, and missing data |
| `SSM2Lavaan()`, `SSM2OpenMx()`, `SSM2Dynr()` | Code that fits a model with lavaan, OpenMx, or dynr |
| `SSMMomentsWide()`, `SSMPulse()`, `SSMPseudoTrue()` | Implied moments, pulse responses, and pseudo-true values |
| `TestStability()`, `TestStationarity()`, `TestPhi()`, `ProjectToStability()`, `ProjectToHurwitz()` | Stability and stationarity tests and projections |
| `RealizedMoments()` | Realized moments and rejection or projection rates of screened person-specific matrices |

The `as.data.frame()`, `as.matrix()`, `plot()`, and `print()` methods
are available for the simulated data.

## Documentation

See [GitHub
Pages](https://jeksterslab.github.io/simStateSpace/index.html) for
package documentation, including examples for each model and for panel
models (random intercept cross-lagged panel model, STARTS model, latent
change score model, and latent curve model with structured residuals).

## Citation

To cite `simStateSpace` in publications, please cite Pesigan et al.
(2025).

## References

<div id="refs" class="references csl-bib-body hanging-indent"
data-entry-spacing="0" data-line-spacing="2">

<div id="ref-Pesigan-Russell-Chow-2025a" class="csl-entry">

Pesigan, I. J. A., Russell, M. A., & Chow, S.-M. (2025). Inferences and
effect sizes for direct, indirect, and total effects in continuous-time
mediation models. *Psychological Methods*.
<https://doi.org/10.1037/met0000779>

</div>

<div id="ref-RCoreTeam-2026" class="csl-entry">

R Core Team. (2026). *R: A language and environment for statistical
computing*. R Foundation for Statistical Computing.
<https://www.R-project.org/>

</div>

</div>
