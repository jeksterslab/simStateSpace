# Simulate Data from the Linear Stochastic Differential Equation Model using a State Space Model Parameterization (Individual-Varying Parameters)

This function simulates data from the linear stochastic differential
equation model using a state space model parameterization. It assumes
that the parameters can vary across individuals.

## Usage

``` r
SimSSMLinSDEIVary(
  n,
  time,
  delta_t = 1,
  mu0,
  sigma0_l,
  iota,
  phi,
  sigma_l,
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

  Numeric. Time interval: a positive number (equal intervals), a numeric
  vector of `time - 1` positive intervals (the same intervals for every
  person), or a list of `n` such vectors (person-specific intervals).
  Each interval is discretized exactly, and the `time` column holds the
  cumulative times. See
  [`ScheduleRandom()`](https://jeksterslab.github.io/simStateSpace/reference/ScheduleRandom.md),
  [`ScheduleExp()`](https://jeksterslab.github.io/simStateSpace/reference/ScheduleExp.md),
  and
  [`ScheduleBurst()`](https://jeksterslab.github.io/simStateSpace/reference/ScheduleBurst.md).
  Distinct intervals are discretized one by one; with a multithreaded
  BLAS, set it to one thread (for example, `OPENBLAS_NUM_THREADS=1`) for
  speed.

- mu0:

  List of numeric vectors. Each element of the list is the mean of
  initial latent variable values (\\(\boldsymbol{\mu}\_{0}\\)).

- sigma0_l:

  List of numeric matrices. Each element of the list is the Cholesky
  factorization (`t(chol(sigma0))`) of the covariance matrix of initial
  latent variable values (\\(\boldsymbol{\Sigma}\_{0}\\)).

- iota:

  List of numeric vectors. Each element of the list is an unobserved
  term that is constant over time (\\(\boldsymbol{\iota}\\)).

- phi:

  List of numeric matrix. Each element of the list is the drift matrix
  which represents the rate of change of the solution in the absence of
  any random fluctuations (\\(\boldsymbol{\Phi}\\)).

- sigma_l:

  List of numeric matrix. Each element of the list is the Cholesky
  factorization (`t(chol(sigma))`) of the covariance matrix of
  volatility or randomness in the process \\(\boldsymbol{\Sigma}\\).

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
  [`SimSSMLinSDEFixed()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMLinSDEFixed.md)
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
`iota`, `phi`, `sigma_l`, `nu`, `lambda`, `theta_l`, `gamma`, or
`kappa`) is less than `n`, the function will cycle through the available
values.

For individual \\(i\\), the type 0 model of
[`SimSSMLinSDEFixed()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMLinSDEFixed.md)
becomes \$\$ \boldsymbol{y}\_{i, t} = \boldsymbol{\nu}\_{i} +
\boldsymbol{\Lambda}\_{i} \boldsymbol{\eta}\_{i, t} +
\boldsymbol{\varepsilon}\_{i, t}, \quad \mathrm{with} \quad
\boldsymbol{\varepsilon}\_{i, t} \sim \mathcal{N} \left( \boldsymbol{0},
\boldsymbol{\Theta}\_{i} \right) \$\$ and \$\$ \mathrm{d}
\boldsymbol{\eta}\_{i, t} = \left( \boldsymbol{\iota}\_{i} +
\boldsymbol{\Phi}\_{i} \boldsymbol{\eta}\_{i, t} \right) \mathrm{d}t +
\boldsymbol{\Sigma}\_{i}^{\frac{1}{2}} \mathrm{d} \boldsymbol{W}\_{i, t}
\$\$ with the initial condition \\( \boldsymbol{\eta}\_{i, 0} \sim
\mathcal{N} \left( \boldsymbol{\mu}\_{0, i}, \boldsymbol{\Sigma}\_{0, i}
\right) \\).

The covariate coefficients of types 1 and 2
(\\(\boldsymbol{\Gamma}\_{i}\\) and \\(\boldsymbol{\kappa}\_{i}\\)) vary
across individuals in the same way. The covariates enter the drift and
are held constant over each interval (see the fixed-parameter function
of this model).

## References

Chow, S.-M., Ho, M. R., Hamaker, E. L., & Dolan, C. V. (2010).
Equivalence and differences between structural equation modeling and
state-space modeling techniques. *Structural Equation Modeling: A
Multidisciplinary Journal*, 17(2), 303-332.
[doi:10.1080/10705511003661553](https://doi.org/10.1080/10705511003661553)

Chow, S.-M., Losardo, D., Park, J., & Molenaar, P. C. M. (2023).
Continuous-time dynamic models: Connections to structural equation
models and other discrete-time models. In R. H. Hoyle (Ed.), Handbook of
structural equation modeling (2nd ed.). The Guilford Press.

Harvey, A. C. (1990). Forecasting, structural time series models and the
Kalman filter. Cambridge University Press.
[doi:10.1017/cbo9781107049994](https://doi.org/10.1017/cbo9781107049994)

## See also

Other Linear Stochastic Differential Equation Model Functions:
[`ExpMat()`](https://jeksterslab.github.io/simStateSpace/reference/ExpMat.md),
[`LinSDECovDeltaT()`](https://jeksterslab.github.io/simStateSpace/reference/LinSDECovDeltaT.md),
[`LinSDECovEta()`](https://jeksterslab.github.io/simStateSpace/reference/LinSDECovEta.md),
[`LinSDECovY()`](https://jeksterslab.github.io/simStateSpace/reference/LinSDECovY.md),
[`LinSDEInterceptEta()`](https://jeksterslab.github.io/simStateSpace/reference/LinSDEInterceptEta.md),
[`LinSDEInterceptY()`](https://jeksterslab.github.io/simStateSpace/reference/LinSDEInterceptY.md),
[`LinSDEMeanEta()`](https://jeksterslab.github.io/simStateSpace/reference/LinSDEMeanEta.md),
[`LinSDEMeanY()`](https://jeksterslab.github.io/simStateSpace/reference/LinSDEMeanY.md),
[`LogMat()`](https://jeksterslab.github.io/simStateSpace/reference/LogMat.md),
[`ProjectToHurwitz()`](https://jeksterslab.github.io/simStateSpace/reference/ProjectToHurwitz.md),
[`SimPhiN()`](https://jeksterslab.github.io/simStateSpace/reference/SimPhiN.md),
[`SimPhiN2()`](https://jeksterslab.github.io/simStateSpace/reference/SimPhiN2.md),
[`SimPhiNCovariate()`](https://jeksterslab.github.io/simStateSpace/reference/SimPhiNCovariate.md),
[`SimSSMLinSDEFixed()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMLinSDEFixed.md)

## Author

Ivan Jacob Agaloos Pesigan

## Examples

``` r
# Prepare parameters --------------------------------------------------------
# In this example, phi varies across individuals.
set.seed(42)
## number of individuals
n <- 5
## time points
time <- 50
delta_t <- 0.10
## dynamic structure
p <- 2
mu0 <- list(
  c(-3.0, 1.5)
)
sigma0 <- 0.001 * diag(p)
sigma0_l <- list(
  t(chol(sigma0))
)
iota <- list(
  c(0.317, 0.230)
)
phi <- list(
  -0.1 * diag(p),
  -0.2 * diag(p),
  -0.3 * diag(p),
  -0.4 * diag(p),
  -0.5 * diag(p)
)
sigma <- matrix(
  data = c(
    2.79,
    0.06,
    0.06,
    3.27
  ),
  nrow = p
)
sigma_l <- list(
  t(chol(sigma))
)
## measurement model
k <- 2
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
ssm <- SimSSMLinSDEIVary(
  n = n,
  time = time,
  delta_t = delta_t,
  mu0 = mu0,
  sigma0_l = sigma0_l,
  iota = iota,
  phi = phi,
  sigma_l = sigma_l,
  nu = nu,
  lambda = lambda,
  theta_l = theta_l,
  type = 0
)

plot(ssm)



# Type 1 --------------------------------------------------------------------
ssm <- SimSSMLinSDEIVary(
  n = n,
  time = time,
  delta_t = delta_t,
  mu0 = mu0,
  sigma0_l = sigma0_l,
  iota = iota,
  phi = phi,
  sigma_l = sigma_l,
  nu = nu,
  lambda = lambda,
  theta_l = theta_l,
  type = 1,
  x = x,
  gamma = gamma
)

plot(ssm)



# Type 2 --------------------------------------------------------------------
ssm <- SimSSMLinSDEIVary(
  n = n,
  time = time,
  delta_t = delta_t,
  mu0 = mu0,
  sigma0_l = sigma0_l,
  iota = iota,
  phi = phi,
  sigma_l = sigma_l,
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
