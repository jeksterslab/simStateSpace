# General Cross-Lagged Panel Model in State Space Form

This function returns the state space parameters of the stationary core
of the general cross-lagged panel model (GCLM; Zyphur et al., 2020):
random intercepts plus a first-order vector autoregressive moving
average process, for \\(k\\) observed variables, ready for
[`SimSSMFixed()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMFixed.md)
and
[`SimSSMIVary()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMIVary.md).

## Usage

``` r
GCLM2SSM(
  mu,
  sigma_trait_l,
  beta,
  m,
  psi_l,
  theta_l = NULL,
  sigma0_dyn_l = NULL
)
```

## Arguments

- mu:

  Numeric vector of length \\(k\\). Means of the traits (the grand means
  of the observed variables).

- sigma_trait_l:

  Numeric \\(k \times k\\) matrix. Cholesky factor
  (`t(chol(sigma_trait))`) of the covariance matrix of the traits.

- beta:

  Numeric \\(k \times k\\) matrix. Autoregressive and cross-lagged
  effects of the dynamic states.

- m:

  Numeric \\(k \times k\\) matrix. Moving average (lagged shock)
  effects.

- psi_l:

  Numeric \\(k \times k\\) matrix. Cholesky factor (`t(chol(psi))`) of
  the process noise covariance matrix of the dynamic states.

- theta_l:

  Numeric \\(k \times k\\) matrix or `NULL`. Cholesky factor
  (`t(chol(theta))`) of the measurement error covariance matrix. `NULL`
  means no measurement error.

- sigma0_dyn_l:

  Numeric \\(2k \times 2k\\) matrix or `NULL`. Cholesky factor of the
  covariance matrix of the within-person components and shocks at the
  first occasion. `NULL` (default) uses their stationary covariance
  matrix, which requires a stable `beta`.
  [`SSM2Lavaan()`](https://jeksterslab.github.io/simStateSpace/reference/SSM2Lavaan.md),
  [`SSM2OpenMx()`](https://jeksterslab.github.io/simStateSpace/reference/SSM2OpenMx.md),
  and
  [`SSM2Dynr()`](https://jeksterslab.github.io/simStateSpace/reference/SSM2Dynr.md)
  fit the model with a first shock that has the covariance matrix
  \\(\boldsymbol{\Psi}\\), as every other shock, and stop when
  `sigma0_dyn_l` gives it another one.

## Value

Returns an object of class `c("<model>", "ssmmodel")`, a list with the
elements

- `mu0`, `sigma0_l`, `alpha`, `beta`, `psi_l`, `nu`, `lambda`,
  `theta_l`: the state space parameters, named as the arguments of
  [`SimSSMFixed()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMFixed.md);

- `states`: names of the states;

- `dynamic`: indices of the dynamic states (the states that carry the
  lagged effects);

- `model`: name of the model;

- `par`: the model parameters as given.

## Details

\$\$ \mathbf{y}\_{i, t} = \boldsymbol{\eta}^{\mathrm{trait}}\_{i} +
\boldsymbol{\eta}^{\mathrm{within}}\_{i, t} +
\boldsymbol{\varepsilon}\_{i, t}, \quad
\boldsymbol{\eta}^{\mathrm{within}}\_{i, t} = \boldsymbol{\beta}
\boldsymbol{\eta}^{\mathrm{within}}\_{i, t - 1} + \mathbf{M}
\boldsymbol{\zeta}\_{i, t - 1} + \boldsymbol{\zeta}\_{i, t}, \$\$ where
\\(\mathbf{M}\\) holds the moving average (lagged shock) effects. The
state vector stacks the traits, the within-person components, and the
shocks \\(\boldsymbol{\zeta}\_{i, t}\\), so that the shock enters both
the within-person components and the shock states. Time-varying loadings
of the unit effects and occasion-specific effects of the full GCLM are
not included.

## References

Zyphur, M. J., Allison, P. D., Tay, L., Voelkle, M. C., Preacher, K. J.,
Zhang, Z., Hamaker, E. L., Shamsollahi, A., Pierides, D. C., Koval, P.,
& Diener, E. (2020). From data to causes I: Building a general
cross-lagged panel model (GCLM). *Organizational Research Methods*,
*23*(4), 651–687.
[doi:10.1177/1094428119847278](https://doi.org/10.1177/1094428119847278)

## See also

Other Model Translator Functions:
[`CLPM2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/CLPM2SSM.md),
[`CTPanel2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/CTPanel2SSM.md),
[`LCMSR2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/LCMSR2SSM.md),
[`LCS2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/LCS2SSM.md),
[`RICLPM2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/RICLPM2SSM.md),
[`STARTS2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/STARTS2SSM.md),
[`SimSSMLCMSR()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMLCMSR.md),
[`SimSSMLCS()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMLCS.md),
[`SimSSMRICLPM()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMRICLPM.md),
[`print.ssmmodel()`](https://jeksterslab.github.io/simStateSpace/reference/print.ssmmodel.md)

## Examples

``` r
GCLM2SSM(
  mu = c(0, 0),
  sigma_trait_l = t(chol(matrix(data = c(0.5, 0.25, 0.25, 0.5), nrow = 2))),
  beta = matrix(data = c(0.5, 0.2, 0.1, 0.5), nrow = 2),
  m = matrix(data = c(0.2, 0.1, 0.1, 0.2), nrow = 2),
  psi_l = t(chol(matrix(data = c(0.4, 0.12, 0.12, 0.4), nrow = 2)))
)
#> 
#> State space form of the model: gclm 
#> 
#> States: trait_1, trait_2, within_1, within_2, shock_1, shock_2 
#> Dynamic states: within_1, within_2 
#> 
#> mu0
#>  trait_1  trait_2 within_1 within_2  shock_1  shock_2 
#>        0        0        0        0        0        0 
#> 
#> sigma0_l
#>          trait_1 trait_2 within_1 within_2 shock_1 shock_2
#> trait_1   0.7071  0.0000   0.0000   0.0000   0.000  0.0000
#> trait_2   0.3536  0.6124   0.0000   0.0000   0.000  0.0000
#> within_1  0.0000  0.0000   0.8850   0.0000   0.000  0.0000
#> within_2  0.0000  0.0000   0.5521   0.7684   0.000  0.0000
#> shock_1   0.0000  0.0000   0.4520  -0.1686   0.409  0.0000
#> shock_2   0.0000  0.0000   0.1356   0.4231   0.318  0.3186
#> 
#> alpha
#>  trait_1  trait_2 within_1 within_2  shock_1  shock_2 
#>        0        0        0        0        0        0 
#> 
#> beta
#>          trait_1 trait_2 within_1 within_2 shock_1 shock_2
#> trait_1        1       0      0.0      0.0     0.0     0.0
#> trait_2        0       1      0.0      0.0     0.0     0.0
#> within_1       0       0      0.5      0.1     0.2     0.1
#> within_2       0       0      0.2      0.5     0.1     0.2
#> shock_1        0       0      0.0      0.0     0.0     0.0
#> shock_2        0       0      0.0      0.0     0.0     0.0
#> 
#> psi_l
#>          trait_1 trait_2 within_1 within_2 shock_1 shock_2
#> trait_1        0       0   0.0000   0.0000       0       0
#> trait_2        0       0   0.0000   0.0000       0       0
#> within_1       0       0   0.6325   0.0000       0       0
#> within_2       0       0   0.1897   0.6033       0       0
#> shock_1        0       0   0.6325   0.0000       0       0
#> shock_2        0       0   0.1897   0.6033       0       0
#> 
#> nu
#> y_1 y_2 
#>   0   0 
#> 
#> lambda
#>     trait_1 trait_2 within_1 within_2 shock_1 shock_2
#> y_1       1       0        1        0       0       0
#> y_2       0       1        0        1       0       0
#> 
#> theta_l
#>     y_1 y_2
#> y_1   0   0
#> y_2   0   0
```
