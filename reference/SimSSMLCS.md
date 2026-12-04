# Simulate Data from the Latent Change Score Model

This function simulates data from the Latent Change Score Model through
its state space form, given by
[`LCS2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/LCS2SSM.md).

## Usage

``` r
SimSSMLCS(
  n,
  time,
  mu0,
  sigma0_l,
  b,
  psi_l = NULL,
  theta_l = NULL,
  slope = TRUE,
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

- mu0:

  Numeric vector of length \\(2k\\) (\\(k\\) with `slope = FALSE`).
  Means of the levels at the first occasion, then of the slopes.

- sigma0_l:

  Numeric \\(2k \times 2k\\) matrix (\\(k \times k\\) with
  `slope = FALSE`). Cholesky factor (`t(chol(sigma0))`) of the
  covariance matrix of the levels at the first occasion and the slopes.

- b:

  Numeric \\(k \times k\\) matrix. Self-feedback (diagonal) and coupling
  (off-diagonal) effects.

- psi_l:

  Numeric \\(k \times k\\) matrix or `NULL`. Cholesky factor
  (`t(chol(psi))`) of the covariance matrix of the innovations of the
  changes. `NULL` means no innovations.

- theta_l:

  Numeric \\(k \times k\\) matrix or `NULL`. Cholesky factor
  (`t(chol(theta))`) of the measurement error covariance matrix. `NULL`
  means no measurement error.

- slope:

  Logical. If `TRUE` (default), the model has constant slopes.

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
[`LCS2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/LCS2SSM.md),
then simulates as
[`SimSSMFixed()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMFixed.md)
does. The rows of `gamma` follow the states in the order of the element
`states` of
[`LCS2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/LCS2SSM.md).
The result of
[`LCS2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/LCS2SSM.md)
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
[`SimSSMLCMSR()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMLCMSR.md),
[`SimSSMRICLPM()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMRICLPM.md),
[`print.ssmmodel()`](https://jeksterslab.github.io/simStateSpace/reference/print.ssmmodel.md)

## Examples

``` r
sim <- SimSSMLCS(
  n = 5,
  time = 6,
  mu0 = c(2, 1, 0.5, 0.4),
  sigma0_l = t(chol(diag(x = c(1, 1, 0.25, 0.25)))),
  b = matrix(data = c(-0.2, 0.2, 0.1, -0.3), nrow = 2),
  theta_l = diag(x = sqrt(0.2), nrow = 2)
)
head(as.data.frame(sim))
#>   id time        y1         y2
#> 1  1    0 1.5447267 -0.7959686
#> 2  1    1 0.9089674 -0.3283811
#> 3  1    2 0.8832285  0.1656476
#> 4  1    3 1.6237734  0.1450975
#> 5  1    4 0.6275913  0.5016440
#> 6  1    5 0.9093226 -0.1260823
plot(sim)


```
