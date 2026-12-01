# simStateSpace: Simulate Data from State Space Models

[![DOI](https://zenodo.org/badge/DOI/10.1037/met0000779.svg)](https://doi.org/10.1037/met0000779)
[![CRAN
Status](https://www.r-pkg.org/badges/version/simStateSpace)](https://cran.r-project.org/package=simStateSpace)
[![R-Universe
Status](https://jeksterslab.r-universe.dev/badges/simStateSpace)](https://jeksterslab.r-universe.dev)
[![Make
Project](https://github.com/jeksterslab/simStateSpace/actions/workflows/make.yml/badge.svg)](https://github.com/jeksterslab/simStateSpace/actions/workflows/make.yml)
[![R-CMD-check-standard](https://github.com/jeksterslab/simStateSpace/actions/workflows/check-standard.yml/badge.svg)](https://github.com/jeksterslab/simStateSpace/actions/workflows/check-standard.yml)
[![R-CMD-check-oldrel](https://github.com/jeksterslab/simStateSpace/actions/workflows/check-oldrel.yml/badge.svg)](https://github.com/jeksterslab/simStateSpace/actions/workflows/check-oldrel.yml)
[![R Package Test
Coverage](https://github.com/jeksterslab/simStateSpace/actions/workflows/test-coverage.yml/badge.svg)](https://github.com/jeksterslab/simStateSpace/actions/workflows/test-coverage.yml)
[![Lint R
Package](https://github.com/jeksterslab/simStateSpace/actions/workflows/lint.yml/badge.svg)](https://github.com/jeksterslab/simStateSpace/actions/workflows/lint.yml)
[![Package Website (GitHub
Pages)](https://github.com/jeksterslab/simStateSpace/actions/workflows/pkgdown-gh-pages.yml/badge.svg)](https://github.com/jeksterslab/simStateSpace/actions/workflows/pkgdown-gh-pages.yml)
[![Compile
LaTeX](https://github.com/jeksterslab/simStateSpace/actions/workflows/latex.yml/badge.svg)](https://github.com/jeksterslab/simStateSpace/actions/workflows/latex.yml)
[![Shell
Check](https://github.com/jeksterslab/simStateSpace/actions/workflows/shellcheck.yml/badge.svg)](https://github.com/jeksterslab/simStateSpace/actions/workflows/shellcheck.yml)
[![pages-build-deployment](https://github.com/jeksterslab/simStateSpace/actions/workflows/pages/pages-build-deployment/badge.svg)](https://github.com/jeksterslab/simStateSpace/actions/workflows/pages/pages-build-deployment)
[![codecov](https://codecov.io/gh/jeksterslab/simStateSpace/branch/main/graph/badge.svg?token=KVLUET3DJ6)](https://codecov.io/gh/jeksterslab/simStateSpace)

## Description

Provides a streamlined and user-friendly framework for simulating data
in state space models, particularly when the number of subjects/units
(n) exceeds one, a scenario commonly encountered in social and
behavioral sciences. This package was designed to generate data for the
simulations performed in Pesigan, Russell, and Chow (2025:
<https://doi.org/10.1037/met0000779>).

## Installation

You can install the CRAN release of `simStateSpace` with:

\
[`install.packages`](https://rdrr.io/r/utils/install.packages.html)`(``"simStateSpace"``)`

You can install the development version of `simStateSpace` from
[GitHub](https://github.com/jeksterslab/simStateSpace) with:

\
`if`` ``(``!`[`require`](https://rdrr.io/r/base/library.html)`(`[`"pak"`](https://pak.r-lib.org/)`)``)`` `[`install.packages`](https://rdrr.io/r/utils/install.packages.html)`(``"pak"``)`\
`pak``::`[`pkg_install`](https://pak.r-lib.org/reference/pkg_install.html)`(``"jeksterslab/simStateSpace"``)`

## Example

In this example, data are simulated from a first-order vector
autoregressive model with two variables for five individuals measured at
fifty time points, using the
[`SimSSMVARFixed()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMVARFixed.md)
function. The first variable predicts the second at the next time point,
but not the other way around.

\
[`library`](https://rdrr.io/r/base/library.html)`(``package ``=`` ``"simStateSpace"``)`

### Set the model parameters.

\
`alpha`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``0``, ``0``)`\
`beta`` ``<-`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(`\
`  data ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(`\
`    ``0.5``, ``0.2``,`\
`    ``0.0``, ``0.4`\
`  ``)``,`\
`  nrow ``=`` ``2`\
`)`\
`psi`` ``<-`` `[`diag`](https://rdrr.io/r/base/diag.html)`(``x ``=`` ``0.1``, nrow ``=`` ``2``)`

The initial condition is set to the steady-state mean vector and
covariance matrix of the process.

\
`mu0`` ``<-`` `[`SSMMeanEta`](https://jeksterslab.github.io/simStateSpace/reference/SSMMeanEta.md)`(``beta ``=`` ``beta``, alpha ``=`` ``alpha``)`\
`sigma0`` ``<-`` `[`SSMCovEta`](https://jeksterslab.github.io/simStateSpace/reference/SSMCovEta.md)`(``beta ``=`` ``beta``, psi ``=`` ``psi``)`

### Simulate the data.

\
[`set.seed`](https://rdrr.io/r/base/Random.html)`(``42``)`\
`sim`` ``<-`` `[`SimSSMVARFixed`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMVARFixed.md)`(`\
`  n ``=`` ``5``,`\
`  time ``=`` ``50``,`\
`  mu0 ``=`` ``mu0``,`\
`  sigma0_l ``=`` `[`t`](https://rdrr.io/r/base/t.html)`(`[`chol`](https://rdrr.io/r/base/chol.html)`(``sigma0``)``)``,`\
`  alpha ``=`` ``alpha``,`\
`  beta ``=`` ``beta``,`\
`  psi_l ``=`` `[`t`](https://rdrr.io/r/base/t.html)`(`[`chol`](https://rdrr.io/r/base/chol.html)`(``psi``)``)`\
`)`

### Convert the data to a data frame (long format).

\
`data`` ``<-`` `[`as.data.frame`](https://rdrr.io/r/base/as.data.frame.html)`(``x ``=`` ``sim``)`\
[`head`](https://rdrr.io/r/utils/head.html)`(``data``)`\
`#>   id time         y1          y2`\
`#> 1  1    0 -0.1940770  0.26782025`\
`#> 2  1    1  0.6041807  0.16278091`\
`#> 3  1    2  0.4301179 -0.01174823`\
`#> 4  1    3  0.5275478  0.48950009`\
`#> 5  1    4  0.1561974  0.85910238`\
`#> 6  1    5  0.1056374  0.35938559`

### Plot the data.

\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``x ``=`` ``sim``)`

![](reference/figures/vignettes-unnamed-chunk-7-1.png)![](reference/figures/vignettes-unnamed-chunk-7-2.png)

## Screening and Realized Moments

Person-specific transition matrices drawn with
[`SimBetaN()`](https://jeksterslab.github.io/simStateSpace/reference/SimBetaN.md)
are redrawn until each one is stationary. The screening changes the
distribution of the draws, so the realized moments can differ from the
nominal values. The attribute `draws` records the number of draws made
for each accepted matrix, and
[`RealizedMoments()`](https://jeksterslab.github.io/simStateSpace/reference/RealizedMoments.md)
returns the realized means, their Monte Carlo standard errors, the
covariance matrix, and the rejection rate.
[`SimBetaN2()`](https://jeksterslab.github.io/simStateSpace/reference/SimBetaN2.md)
and
[`SimPhiN2()`](https://jeksterslab.github.io/simStateSpace/reference/SimPhiN2.md)
project the draws instead, and record the projected draws in the
attribute `projected`.

\
[`set.seed`](https://rdrr.io/r/base/Random.html)`(``42``)`\
`beta_i`` ``<-`` `[`SimBetaN`](https://jeksterslab.github.io/simStateSpace/reference/SimBetaN.md)`(`\
`  n ``=`` ``1000``,`\
`  beta ``=`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(``data ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0.7``, ``0.0``, ``0.0``, ``0.6``)``, nrow ``=`` ``2``)``,`\
`  vcov_beta_vec_l ``=`` `[`t`](https://rdrr.io/r/base/t.html)`(`[`chol`](https://rdrr.io/r/base/chol.html)`(``0.04`` ``*`` `[`diag`](https://rdrr.io/r/base/diag.html)`(``4``)``)``)`\
`)`\
[`RealizedMoments`](https://jeksterslab.github.io/simStateSpace/reference/RealizedMoments.md)`(``x ``=`` ``beta_i``)`\
`#> Realized moments of 1000 matrices`\
`#> `\
`#> Mean:`\
`#>        [,1]   [,2]`\
`#> [1,] 0.6655 0.0130`\
`#> [2,] 0.0011 0.5868`\
`#> `\
`#> Monte Carlo standard error of the mean:`\
`#>        [,1]   [,2]`\
`#> [1,] 0.0055 0.0061`\
`#> [2,] 0.0063 0.0058`\
`#> `\
`#> Variances of the elements (column-major order):`\
`#> [1] 0.0303 0.0401 0.0375 0.0339`\
`#> `\
`#> Draws: 1121 `\
`#> Rejection rate: 0.1079`

To report the true values of a simulation study on the realized scale,
draw a large number of matrices (for example, `1e5`) once, with the
settings of the study.

## Other Features

The package provides the following functions, grouped as in the
[reference
index](https://jeksterslab.github.io/simStateSpace/reference/index.html).

| Function | Purpose |
|----|----|
| [`SimSSMFixed()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMFixed.md), [`SimSSMIVary()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMIVary.md) | State space model, with fixed or individual-varying parameters |
| [`SimSSMLinGrowth()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMLinGrowth.md), [`SimSSMLinGrowthIVary()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMLinGrowthIVary.md) | Linear growth curve model |
| [`SimSSMVARFixed()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMVARFixed.md), [`SimSSMVARIVary()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMVARIVary.md) | Vector autoregressive model |
| [`SimSSMLinSDEFixed()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMLinSDEFixed.md), [`SimSSMLinSDEIVary()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMLinSDEIVary.md) | Linear stochastic differential equation model |
| [`SimSSMOUFixed()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMOUFixed.md), [`SimSSMOUIVary()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMOUIVary.md) | Ornstein-Uhlenbeck model |
| [`SimBetaN()`](https://jeksterslab.github.io/simStateSpace/reference/SimBetaN.md), [`SimPhiN()`](https://jeksterslab.github.io/simStateSpace/reference/SimPhiN.md), [`SimAlphaN()`](https://jeksterslab.github.io/simStateSpace/reference/SimAlphaN.md), [`SimIotaN()`](https://jeksterslab.github.io/simStateSpace/reference/SimIotaN.md), [`SimCovN()`](https://jeksterslab.github.io/simStateSpace/reference/SimCovN.md), [`SimMVN()`](https://jeksterslab.github.io/simStateSpace/reference/SimMVN.md), … | Random parameters that vary across individuals |
| [`SSMMeanEta()`](https://jeksterslab.github.io/simStateSpace/reference/SSMMeanEta.md), [`SSMCovEta()`](https://jeksterslab.github.io/simStateSpace/reference/SSMCovEta.md), [`LinSDEMeanEta()`](https://jeksterslab.github.io/simStateSpace/reference/LinSDEMeanEta.md), [`LinSDECovEta()`](https://jeksterslab.github.io/simStateSpace/reference/LinSDECovEta.md), … | Steady-state means, covariances, and intercepts |
| [`LinSDE2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/LinSDE2SSM.md), [`SSM2LinSDE()`](https://jeksterslab.github.io/simStateSpace/reference/SSM2LinSDE.md), [`CTVAR2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/CTVAR2SSM.md), [`ExpMat()`](https://jeksterslab.github.io/simStateSpace/reference/ExpMat.md), [`LogMat()`](https://jeksterslab.github.io/simStateSpace/reference/LogMat.md) | Transformations between continuous-time and discrete-time parameters |
| [`TestStability()`](https://jeksterslab.github.io/simStateSpace/reference/TestStability.md), [`TestStationarity()`](https://jeksterslab.github.io/simStateSpace/reference/TestStationarity.md), [`TestPhi()`](https://jeksterslab.github.io/simStateSpace/reference/TestPhi.md), [`ProjectToStability()`](https://jeksterslab.github.io/simStateSpace/reference/ProjectToStability.md), [`ProjectToHurwitz()`](https://jeksterslab.github.io/simStateSpace/reference/ProjectToHurwitz.md) | Stability and stationarity tests and projections |
| [`RealizedMoments()`](https://jeksterslab.github.io/simStateSpace/reference/RealizedMoments.md) | Realized moments and rejection or projection rates of screened person-specific matrices |

The [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html),
[`as.matrix()`](https://rdrr.io/r/base/matrix.html),
[`plot()`](https://rdrr.io/r/graphics/plot.default.html), and
[`print()`](https://rdrr.io/r/base/print.html) methods are available for
the simulated data.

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

Pesigan, I. J. A., Russell, M. A., & Chow, S.-M. (2025). Inferences and
effect sizes for direct, indirect, and total effects in continuous-time
mediation models. *Psychological Methods*.
<https://doi.org/10.1037/met0000779>

R Core Team. (2026). *R: A language and environment for statistical
computing*. R Foundation for Statistical Computing.
<https://www.R-project.org/>
