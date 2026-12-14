# Simulate Data from the Vector Autoregressive Model (Individual-Varying Parameters)

This function simulates data from the vector autoregressive model using
a state space model parameterization. It assumes that the parameters can
vary across individuals.

## Usage

``` r
SimSSMVARIVary(
  n,
  time,
  mu0,
  sigma0_l,
  alpha,
  beta,
  psi_l,
  type = 0,
  x = NULL,
  gamma = NULL
)
```

## Arguments

- n:

  Positive integer. Number of individuals.

- time:

  Positive integer. Number of time points.

- mu0:

  List of numeric vectors. Each element of the list is the mean of
  initial latent variable values (\\(\boldsymbol{\mu}\_{0}\\)).

- sigma0_l:

  List of numeric matrices. Each element of the list is the Cholesky
  factorization (`t(chol(sigma0))`) of the covariance matrix of initial
  latent variable values (\\(\boldsymbol{\Sigma}\_{0}\\)).

- alpha:

  List of numeric vectors. Each element of the list is the vector of
  constant values for the dynamic model (\\(\boldsymbol{\alpha}\\)).

- beta:

  List of numeric matrices. Each element of the list is the transition
  matrix relating the values of the latent variables at the previous to
  the current time point (\\(\boldsymbol{\beta}\\)).

- psi_l:

  List of numeric matrices. Each element of the list is the Cholesky
  factorization (`t(chol(psi))`) of the covariance matrix of the process
  noise (\\(\boldsymbol{\Psi}\\)).

- type:

  Integer. State space model type. See Details in
  [`SimSSMVARFixed()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMVARFixed.md)
  for more information.

- x:

  List. Each element of the list is a matrix of covariates for each
  individual `i` in `n`. The number of columns in each matrix should be
  equal to `time`.

- gamma:

  List of numeric matrices. Each element of the list is the matrix
  linking the covariates to the latent variables at current time point
  (\\(\boldsymbol{\Gamma}\\)).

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

Parameters can vary across individuals by providing a list of parameter
values. If the length of any of the parameters (`mu0`, `sigma0_l`,
`alpha`, `beta`, `psi_l`, or `gamma`) is less than `n`, the function
will cycle through the available values.

For individual \\(i\\), the type 0 model of
[`SimSSMVARFixed()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMVARFixed.md)
becomes \\(\boldsymbol{y}\_{i, t} = \boldsymbol{\eta}\_{i, t}\\) and
\$\$ \boldsymbol{\eta}\_{i, t} = \boldsymbol{\alpha}\_{i} +
\boldsymbol{\beta}\_{i} \boldsymbol{\eta}\_{i, t - 1} +
\boldsymbol{\zeta}\_{i, t}, \quad \mathrm{with} \quad
\boldsymbol{\zeta}\_{i, t} \sim \mathcal{N} \left( \boldsymbol{0},
\boldsymbol{\Psi}\_{i} \right) \$\$ with the initial condition \\(
\boldsymbol{\eta}\_{i, 0} \sim \mathcal{N} \left( \boldsymbol{\mu}\_{0,
i}, \boldsymbol{\Sigma}\_{0, i} \right) \\).

The covariate coefficients of type 1 (\\(\boldsymbol{\Gamma}\_{i}\\))
vary across individuals in the same way. The covariates enter the latent
variables from the second occasion on.

## References

Chow, S.-M., Ho, M. R., Hamaker, E. L., & Dolan, C. V. (2010).
Equivalence and differences between structural equation modeling and
state-space modeling techniques. *Structural Equation Modeling: A
Multidisciplinary Journal*, 17(2), 303-332.
[doi:10.1080/10705511003661553](https://doi.org/10.1080/10705511003661553)

Shumway, R. H., & Stoffer, D. S. (2017). *Time series analysis and its
applications: With R examples* (4th ed.). Springer International
Publishing.
[doi:10.1007/978-3-319-52452-8](https://doi.org/10.1007/978-3-319-52452-8)

## See also

Other Vector Autoregressive Model Functions:
[`CompanionMat()`](https://jeksterslab.github.io/simStateSpace/reference/CompanionMat.md),
[`SimSSMVARFixed()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMVARFixed.md)

## Author

Ivan Jacob Agaloos Pesigan

## Examples

``` r
# Prepare parameters --------------------------------------------------------
# In this example, beta varies across individuals.
set.seed(42)
## number of individuals
n <- 5
## time points
time <- 50
## dynamic structure
p <- 3
mu0 <- list(
  rep(x = 0, times = p)
)
sigma0 <- 0.001 * diag(p)
sigma0_l <- list(
  t(chol(sigma0))
)
alpha <- list(
  rep(x = 0, times = p)
)
beta <- list(
  0.1 * diag(p),
  0.2 * diag(p),
  0.3 * diag(p),
  0.4 * diag(p),
  0.5 * diag(p)
)
psi <- 0.001 * diag(p)
psi_l <- list(
  t(chol(psi))
)
## covariates
j <- 2
x <- lapply(
  X = seq_len(n),
  FUN = function(i) {
    matrix(
      data = stats::rnorm(n = time * j),
      nrow = j,
      ncol = time
    )
  }
)
gamma <- list(
  diag(x = 0.10, nrow = p, ncol = j)
)

# Type 0 --------------------------------------------------------------------
ssm <- SimSSMVARIVary(
  n = n,
  time = time,
  mu0 = mu0,
  sigma0_l = sigma0_l,
  alpha = alpha,
  beta = beta,
  psi_l = psi_l,
  type = 0
)

plot(ssm)




# Type 1 --------------------------------------------------------------------
ssm <- SimSSMVARIVary(
  n = n,
  time = time,
  mu0 = mu0,
  sigma0_l = sigma0_l,
  alpha = alpha,
  beta = beta,
  psi_l = psi_l,
  type = 1,
  x = x,
  gamma = gamma
)

plot(ssm)



```
