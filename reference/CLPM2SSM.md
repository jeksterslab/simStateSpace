# Cross-Lagged Panel Model in State Space Form

This function returns the state space parameters of the cross-lagged
panel model (CLPM) for \\(k\\) observed variables, ready for
[`SimSSMFixed()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMFixed.md)
and
[`SimSSMIVary()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMIVary.md).

## Usage

``` r
CLPM2SSM(mu, beta, psi_l, theta_l = NULL, sigma0_dyn_l = NULL)
```

## Arguments

- mu:

  Numeric vector of length \\(k\\). Means of the observed variables.

- beta:

  Numeric \\(k \times k\\) matrix. Autoregressive and cross-lagged
  effects of the dynamic states.

- psi_l:

  Numeric \\(k \times k\\) matrix. Cholesky factor (`t(chol(psi))`) of
  the process noise covariance matrix of the dynamic states.

- theta_l:

  Numeric \\(k \times k\\) matrix or `NULL`. Cholesky factor
  (`t(chol(theta))`) of the measurement error covariance matrix. `NULL`
  means no measurement error.

- sigma0_dyn_l:

  Numeric matrix or `NULL`. Cholesky factor of the covariance matrix of
  the dynamic states at the first occasion. `NULL` (default) uses their
  stationary covariance matrix, which requires a stable `beta`.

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

The observed scores follow a first-order vector autoregression around
the means \\(\boldsymbol{\mu}\\), \$\$ \boldsymbol{\eta}\_{i, t} =
\left( \mathbf{I} - \boldsymbol{\beta} \right) \boldsymbol{\mu} +
\boldsymbol{\beta} \boldsymbol{\eta}\_{i, t - 1} +
\boldsymbol{\zeta}\_{i, t}, \quad \mathbf{y}\_{i, t} =
\boldsymbol{\eta}\_{i, t} + \boldsymbol{\varepsilon}\_{i, t}, \$\$ with
no person-specific means (no traits). The process starts at its
stationary distribution (unless `sigma0_dyn_l` is given).

## See also

Other Model Translator Functions:
[`CTPanel2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/CTPanel2SSM.md),
[`GCLM2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/GCLM2SSM.md),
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
CLPM2SSM(
  mu = c(3, 2),
  beta = matrix(data = c(0.50, 0.15, 0.10, 0.40), nrow = 2),
  psi_l = t(chol(matrix(data = c(0.5, 0.1, 0.1, 0.5), nrow = 2)))
)
#> 
#> State space form of the model: clpm 
#> 
#> States: process_1, process_2 
#> Dynamic states: process_1, process_2 
#> 
#> mu0
#> process_1 process_2 
#>         3         2 
#> 
#> sigma0_l
#>           process_1 process_2
#> process_1    0.8400    0.0000
#> process_2    0.2711    0.7571
#> 
#> alpha
#> process_1 process_2 
#>      1.30      0.75 
#> 
#> beta
#>           process_1 process_2
#> process_1      0.50       0.1
#> process_2      0.15       0.4
#> 
#> psi_l
#>           process_1 process_2
#> process_1    0.7071    0.0000
#> process_2    0.1414    0.6928
#> 
#> nu
#> y_1 y_2 
#>   0   0 
#> 
#> lambda
#>     process_1 process_2
#> y_1         1         0
#> y_2         0         1
#> 
#> theta_l
#>     y_1 y_2
#> y_1   0   0
#> y_2   0   0
```
