# Simulate Data from the Latent Curve Model with Structured Residuals

This function simulates data from the Latent Curve Model with Structured
Residuals through its state space form, given by
[`LCMSR2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/LCMSR2SSM.md).

## Usage

``` r
SimSSMLCMSR(
  n,
  time,
  mu_growth,
  sigma_growth_l,
  beta,
  psi_l,
  theta_l = NULL,
  sigma0_dyn_l = NULL,
  type = 0,
  x = NULL,
  gamma = NULL,
  kappa = NULL
)
```

## Arguments

- n:

  Positive integer. Number of individuals.

- time:

  Positive integer. Number of time points.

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

- type:

  Integer. State space model type. See Details for more information.

- x:

  List. Each element of the list is a matrix of covariates for each
  individual `i` in `n`. The number of columns in each matrix should be
  equal to `time`.

- gamma:

  Numeric matrix. Matrix linking the covariates to the latent variables
  at current time point (\\(\boldsymbol{\Gamma}\\)).

- kappa:

  Numeric matrix. Matrix linking the covariates to the observed
  variables at current time point (\\(\boldsymbol{\kappa}\\)).

## Value

Returns an object of class `simstatespace` which is a list with the
following elements:

- `call`: Function call.

- `args`: Function arguments.

- `data`: Generated data which is a list of length `n`. Each element of
  `data` is a list with the following elements:

  - `id`: A vector of ID numbers with length `l`, where `l` is the value
    of the function argument `time`.

  - `time`: A vector time points of length `l`.

  - `y`: A `l` by `k` matrix of values for the manifest variables.

  - `eta`: A `l` by `p` matrix of values for the latent variables.

  - `x`: A `l` by `j` matrix of values for the covariates (when
    covariates are included).

- `fun`: Function used.

## Details

The function calls
[`LCMSR2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/LCMSR2SSM.md),
then simulates as
[`SimSSMFixed()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMFixed.md)
does. The rows of `gamma` follow the states in the order of the element
`states` of
[`LCMSR2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/LCMSR2SSM.md).
The result of
[`LCMSR2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/LCMSR2SSM.md)
is stored in `args$ssm`.

## See also

Other Model Translator Functions:
[`CLPM2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/CLPM2SSM.md),
[`CTPanel2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/CTPanel2SSM.md),
[`GCLM2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/GCLM2SSM.md),
[`LCMSR2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/LCMSR2SSM.md),
[`LCS2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/LCS2SSM.md),
[`RICLPM2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/RICLPM2SSM.md),
[`STARTS2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/STARTS2SSM.md),
[`SimSSMLCS()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMLCS.md),
[`SimSSMRICLPM()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMRICLPM.md),
[`print.ssmmodel()`](https://jeksterslab.github.io/simStateSpace/reference/print.ssmmodel.md)

## Examples

``` r
sim <- SimSSMLCMSR(
  n = 5,
  time = 5,
  mu_growth = c(2, 1, 0.5, 0.3),
  sigma_growth_l = t(chol(diag(x = c(1, 1, 0.1, 0.1)))),
  beta = matrix(data = c(0.40, 0.10, 0.15, 0.30), nrow = 2),
  psi_l = t(chol(matrix(data = c(0.4, 0.1, 0.1, 0.4), nrow = 2)))
)
head(as.data.frame(sim))
#>   id time       y1       y2
#> 1  1    0 3.124581 1.122863
#> 2  1    1 4.131349 1.946256
#> 3  1    2 4.372915 1.790936
#> 4  1    3 5.572723 1.325439
#> 5  1    4 7.421613 2.027844
#> 6  2    0 0.979017 1.481717
plot(sim)


```
