# Simulate Data from a State Space Model (Individual-Varying Parameters)

This function simulates data using a state space model. It assumes that
the parameters can vary across individuals.

## Usage

``` r
SimSSMIVary(
  n,
  time,
  delta_t = 1,
  mu0,
  sigma0_l,
  alpha,
  beta,
  psi_l,
  nu,
  lambda,
  theta_l,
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

- delta_t:

  Numeric. Time interval. The default value is `1.0` with an option to
  use a numeric value for the discretized state space model
  parameterization of the linear stochastic differential equation model.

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

- nu:

  List of numeric vectors. Each element of the list is the vector of
  intercept values for the measurement model (\\(\boldsymbol{\nu}\\)).

- lambda:

  List of numeric matrices. Each element of the list is the factor
  loading matrix linking the latent variables to the observed variables
  (\\(\boldsymbol{\Lambda}\\)).

- theta_l:

  List of numeric matrices. Each element of the list is the Cholesky
  factorization (`t(chol(theta))`) of the covariance matrix of the
  measurement error (\\(\boldsymbol{\Theta}\\)).

- type:

  Integer. State space model type. See Details in
  [`SimSSMFixed()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMFixed.md)
  for more information.

- x:

  List. Each element of the list is a matrix of covariates for each
  individual `i` in `n`. The number of columns in each matrix should be
  equal to `time`.

- gamma:

  List of numeric matrices. Each element of the list is the matrix
  linking the covariates to the latent variables at current time point
  (\\(\boldsymbol{\Gamma}\\)).

- kappa:

  List of numeric matrices. Each element of the list is the matrix
  linking the covariates to the observed variables at current time point
  (\\(\boldsymbol{\kappa}\\)).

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
`alpha`, `beta`, `psi_l`, `nu`, `lambda`, `theta_l`, `gamma`, or
`kappa`) is less than `n`, the function will cycle through the available
values.

For individual \\(i\\), the type 0 model of
[`SimSSMFixed()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMFixed.md)
becomes \$\$ \boldsymbol{y}\_{i, t} = \boldsymbol{\nu}\_{i} +
\boldsymbol{\Lambda}\_{i} \boldsymbol{\eta}\_{i, t} +
\boldsymbol{\varepsilon}\_{i, t}, \quad \mathrm{with} \quad
\boldsymbol{\varepsilon}\_{i, t} \sim \mathcal{N} \left( \boldsymbol{0},
\boldsymbol{\Theta}\_{i} \right) \$\$ and \$\$ \boldsymbol{\eta}\_{i, t}
= \boldsymbol{\alpha}\_{i} + \boldsymbol{\beta}\_{i}
\boldsymbol{\eta}\_{i, t - 1} + \boldsymbol{\zeta}\_{i, t}, \quad
\mathrm{with} \quad \boldsymbol{\zeta}\_{i, t} \sim \mathcal{N} \left(
\boldsymbol{0}, \boldsymbol{\Psi}\_{i} \right) \$\$ with the initial
condition \\( \boldsymbol{\eta}\_{i, 0} \sim \mathcal{N} \left(
\boldsymbol{\mu}\_{0, i}, \boldsymbol{\Sigma}\_{0, i} \right) \\).

The covariate coefficients of types 1 and 2
(\\(\boldsymbol{\Gamma}\_{i}\\) and \\(\boldsymbol{\kappa}\_{i}\\)) vary
across individuals in the same way. The covariates enter the latent
variables from the second occasion on.

## References

Chow, S.-M., Ho, M. R., Hamaker, E. L., & Dolan, C. V. (2010).
Equivalence and differences between structural equation modeling and
state-space modeling techniques. *Structural Equation Modeling: A
Multidisciplinary Journal*, 17(2), 303-332.
[doi:10.1080/10705511003661553](https://doi.org/10.1080/10705511003661553)

## See also

Other State Space Model Functions:
[`ProjectToStability()`](https://jeksterslab.github.io/simStateSpace/reference/ProjectToStability.md),
[`RealizedMoments()`](https://jeksterslab.github.io/simStateSpace/reference/RealizedMoments.md),
[`SSMCovEta()`](https://jeksterslab.github.io/simStateSpace/reference/SSMCovEta.md),
[`SSMCovY()`](https://jeksterslab.github.io/simStateSpace/reference/SSMCovY.md),
[`SSMInterceptEta()`](https://jeksterslab.github.io/simStateSpace/reference/SSMInterceptEta.md),
[`SSMInterceptY()`](https://jeksterslab.github.io/simStateSpace/reference/SSMInterceptY.md),
[`SSMMeanEta()`](https://jeksterslab.github.io/simStateSpace/reference/SSMMeanEta.md),
[`SSMMeanY()`](https://jeksterslab.github.io/simStateSpace/reference/SSMMeanY.md),
[`SimAlphaN()`](https://jeksterslab.github.io/simStateSpace/reference/SimAlphaN.md),
[`SimBetaN()`](https://jeksterslab.github.io/simStateSpace/reference/SimBetaN.md),
[`SimBetaN2()`](https://jeksterslab.github.io/simStateSpace/reference/SimBetaN2.md),
[`SimBetaNCovariate()`](https://jeksterslab.github.io/simStateSpace/reference/SimBetaNCovariate.md),
[`SimCovDiagN()`](https://jeksterslab.github.io/simStateSpace/reference/SimCovDiagN.md),
[`SimCovN()`](https://jeksterslab.github.io/simStateSpace/reference/SimCovN.md),
[`SimIotaN()`](https://jeksterslab.github.io/simStateSpace/reference/SimIotaN.md),
[`SimMVN()`](https://jeksterslab.github.io/simStateSpace/reference/SimMVN.md),
[`SimMuN()`](https://jeksterslab.github.io/simStateSpace/reference/SimMuN.md),
[`SimNuN()`](https://jeksterslab.github.io/simStateSpace/reference/SimNuN.md),
[`SimSSMFixed()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMFixed.md),
[`SpectralRadius()`](https://jeksterslab.github.io/simStateSpace/reference/SpectralRadius.md)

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
## measurement model
k <- 3
nu <- list(
  rep(x = 0, times = k)
)
lambda <- list(
  diag(k)
)
theta <- 0.001 * diag(k)
theta_l <- list(
  t(chol(theta))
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
kappa <- list(
  diag(x = 0.10, nrow = k, ncol = j)
)

# Type 0 --------------------------------------------------------------------
ssm <- SimSSMIVary(
  n = n,
  time = time,
  mu0 = mu0,
  sigma0_l = sigma0_l,
  alpha = alpha,
  beta = beta,
  psi_l = psi_l,
  nu = nu,
  lambda = lambda,
  theta_l = theta_l,
  type = 0
)

plot(ssm)




# Type 1 --------------------------------------------------------------------
ssm <- SimSSMIVary(
  n = n,
  time = time,
  mu0 = mu0,
  sigma0_l = sigma0_l,
  alpha = alpha,
  beta = beta,
  psi_l = psi_l,
  nu = nu,
  lambda = lambda,
  theta_l = theta_l,
  type = 1,
  x = x,
  gamma = gamma
)

plot(ssm)




# Type 2 --------------------------------------------------------------------
ssm <- SimSSMIVary(
  n = n,
  time = time,
  mu0 = mu0,
  sigma0_l = sigma0_l,
  alpha = alpha,
  beta = beta,
  psi_l = psi_l,
  nu = nu,
  lambda = lambda,
  theta_l = theta_l,
  type = 2,
  x = x,
  gamma = gamma,
  kappa = kappa
)

plot(ssm)



```
