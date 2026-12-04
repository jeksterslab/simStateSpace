# Latent Curve Model with Structured Residuals in State Space Form

This function returns the state space parameters of the latent curve
model with structured residuals (LCM-SR; Curran et al., 2014) for
\\(k\\) observed variables, ready for
[`SimSSMFixed()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMFixed.md)
and
[`SimSSMIVary()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMIVary.md).

## Usage

``` r
LCMSR2SSM(
  mu_growth,
  sigma_growth_l,
  beta,
  psi_l,
  theta_l = NULL,
  sigma0_dyn_l = NULL
)
```

## Arguments

- mu_growth:

  Numeric vector of length \\(2k\\). Means of the intercepts, then of
  the slopes.

- sigma_growth_l:

  Numeric \\(2k \times 2k\\) matrix. Cholesky factor
  (`t(chol(sigma_growth))`) of the covariance matrix of the intercepts
  and slopes.

- beta:

  Numeric \\(k \times k\\) matrix. Autoregressive and cross-lagged
  effects of the residuals.

- psi_l:

  Numeric \\(k \times k\\) matrix. Cholesky factor (`t(chol(psi))`) of
  the process noise covariance matrix of the residuals.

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

Each variable has a linear trajectory (a random intercept and a random
slope) and residuals around it that follow a first-order vector
autoregression, \$\$ \mathbf{y}\_{i, t} =
\boldsymbol{\eta}^{\mathrm{level}}\_{i, t} +
\boldsymbol{\eta}^{\mathrm{residual}}\_{i, t} +
\boldsymbol{\varepsilon}\_{i, t}, \quad
\boldsymbol{\eta}^{\mathrm{level}}\_{i, t} =
\boldsymbol{\eta}^{\mathrm{level}}\_{i, t - 1} +
\boldsymbol{\eta}^{\mathrm{slope}}\_{i}, \quad
\boldsymbol{\eta}^{\mathrm{residual}}\_{i, t} = \boldsymbol{\beta}
\boldsymbol{\eta}^{\mathrm{residual}}\_{i, t - 1} +
\boldsymbol{\zeta}\_{i, t}, \$\$ where the level at the first occasion
is the intercept. The state vector stacks the levels, the slopes, and
the residuals. The growth factors are uncorrelated with the residuals;
the residuals start at their stationary distribution (unless
`sigma0_dyn_l` is given).

## References

Curran, P. J., Howard, A. L., Bainter, S. A., Lane, S. T., & McGinley,
J. S. (2014). The separation of between-person and within-person
components of individual change over time: A latent curve model with
structured residuals. *Journal of Consulting and Clinical Psychology*,
*82*(5), 879–894.
[doi:10.1037/a0035297](https://doi.org/10.1037/a0035297)

## See also

Other Model Translator Functions:
[`CLPM2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/CLPM2SSM.md),
[`CTPanel2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/CTPanel2SSM.md),
[`GCLM2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/GCLM2SSM.md),
[`LCS2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/LCS2SSM.md),
[`RICLPM2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/RICLPM2SSM.md),
[`STARTS2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/STARTS2SSM.md),
[`SimSSMLCMSR()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMLCMSR.md),
[`SimSSMLCS()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMLCS.md),
[`SimSSMRICLPM()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMRICLPM.md),
[`print.ssmmodel()`](https://jeksterslab.github.io/simStateSpace/reference/print.ssmmodel.md)

## Examples

``` r
LCMSR2SSM(
  mu_growth = c(2, 1, 0.5, 0.3),
  sigma_growth_l = t(chol(diag(x = c(1, 1, 0.1, 0.1)))),
  beta = matrix(data = c(0.40, 0.10, 0.15, 0.30), nrow = 2),
  psi_l = t(chol(matrix(data = c(0.4, 0.1, 0.1, 0.4), nrow = 2)))
)
#> 
#> State space form of the model: lcmsr 
#> 
#> States: level_1, level_2, slope_1, slope_2, residual_1, residual_2 
#> Dynamic states: residual_1, residual_2 
#> 
#> mu0
#>    level_1    level_2    slope_1    slope_2 residual_1 residual_2 
#>        2.0        1.0        0.5        0.3        0.0        0.0 
#> 
#> sigma0_l
#>            level_1 level_2 slope_1 slope_2 residual_1 residual_2
#> level_1          1       0  0.0000  0.0000     0.0000     0.0000
#> level_2          0       1  0.0000  0.0000     0.0000     0.0000
#> slope_1          0       0  0.3162  0.0000     0.0000     0.0000
#> slope_2          0       0  0.0000  0.3162     0.0000     0.0000
#> residual_1       0       0  0.0000  0.0000     0.7153     0.0000
#> residual_2       0       0  0.0000  0.0000     0.2279     0.6356
#> 
#> alpha
#>    level_1    level_2    slope_1    slope_2 residual_1 residual_2 
#>          0          0          0          0          0          0 
#> 
#> beta
#>            level_1 level_2 slope_1 slope_2 residual_1 residual_2
#> level_1          1       0       1       0        0.0       0.00
#> level_2          0       1       0       1        0.0       0.00
#> slope_1          0       0       1       0        0.0       0.00
#> slope_2          0       0       0       1        0.0       0.00
#> residual_1       0       0       0       0        0.4       0.15
#> residual_2       0       0       0       0        0.1       0.30
#> 
#> psi_l
#>            level_1 level_2 slope_1 slope_2 residual_1 residual_2
#> level_1          0       0       0       0     0.0000     0.0000
#> level_2          0       0       0       0     0.0000     0.0000
#> slope_1          0       0       0       0     0.0000     0.0000
#> slope_2          0       0       0       0     0.0000     0.0000
#> residual_1       0       0       0       0     0.6325     0.0000
#> residual_2       0       0       0       0     0.1581     0.6124
#> 
#> nu
#> y_1 y_2 
#>   0   0 
#> 
#> lambda
#>     level_1 level_2 slope_1 slope_2 residual_1 residual_2
#> y_1       1       0       0       0          1          0
#> y_2       0       1       0       0          0          1
#> 
#> theta_l
#>     y_1 y_2
#> y_1   0   0
#> y_2   0   0
```
