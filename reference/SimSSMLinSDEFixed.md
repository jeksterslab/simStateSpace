# Simulate Data from the Linear Stochastic Differential Equation Model using a State Space Model Parameterization (Fixed Parameters)

This function simulates data from the linear stochastic differential
equation model using a state space model parameterization. It assumes
that the parameters remain constant across individuals and over time.

## Usage

``` r
SimSSMLinSDEFixed(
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

  Numeric vector. Mean of initial latent variable values
  (\\(\boldsymbol{\mu}\_{0}\\)).

- sigma0_l:

  Numeric matrix. Cholesky factorization (`t(chol(sigma0))`) of the
  covariance matrix of initial latent variable values
  (\\(\boldsymbol{\Sigma}\_{0}\\)).

- iota:

  Numeric vector of length \\(q\\). An unobserved term that is constant
  over time (\\(\boldsymbol{\iota}\\)).

- phi:

  Numeric \\(q \times q\\) matrix. The drift matrix which represents the
  rate of change of the solution in the absence of any random
  fluctuations (\\(\boldsymbol{\Phi}\\)).

- sigma_l:

  Numeric \\(q \times q\\) matrix. Lower triangular factor of the
  continuous-time diffusion covariance: `sigma_l %*% t(sigma_l)`. For a
  positive-definite covariance matrix `sigma`, use `t(chol(sigma))`. The
  factor must be lower triangular with a non-negative diagonal. Zero and
  positive-semidefinite covariances are allowed.

- nu:

  Numeric vector. Vector of intercept values for the measurement model
  (\\(\boldsymbol{\nu}\\)).

- lambda:

  Numeric matrix. Factor loading matrix linking the latent variables to
  the observed variables (\\(\boldsymbol{\Lambda}\\)).

- theta_l:

  Numeric matrix. Cholesky factorization (`t(chol(theta))`) of the
  covariance matrix of the measurement error
  (\\(\boldsymbol{\Theta}\\)).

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

### Type 0

The measurement model is given by \$\$ \boldsymbol{y}\_{i, t} =
\boldsymbol{\nu} + \boldsymbol{\Lambda} \boldsymbol{\eta}\_{i, t} +
\boldsymbol{\varepsilon}\_{i, t}, \quad \mathrm{with} \quad
\boldsymbol{\varepsilon}\_{i, t} \sim \mathcal{N} \left( \boldsymbol{0},
\boldsymbol{\Theta} \right) \$\$ where \\(\boldsymbol{y}\_{i, t}\\),
\\(\boldsymbol{\eta}\_{i, t}\\), and \\(\boldsymbol{\varepsilon}\_{i,
t}\\) are random variables and \\(\boldsymbol{\nu}\\),
\\(\boldsymbol{\Lambda}\\), and \\(\boldsymbol{\Theta}\\) are model
parameters. \\(\boldsymbol{y}\_{i, t}\\) represents a vector of observed
random variables, \\(\boldsymbol{\eta}\_{i, t}\\) a vector of latent
random variables, and \\(\boldsymbol{\varepsilon}\_{i, t}\\) a vector of
random measurement errors, at time \\(t\\) and individual \\(i\\).
\\(\boldsymbol{\nu}\\) denotes a vector of intercepts,
\\(\boldsymbol{\Lambda}\\) a matrix of factor loadings, and
\\(\boldsymbol{\Theta}\\) the covariance matrix of
\\(\boldsymbol{\varepsilon}\\).

An alternative representation of the measurement error is given by \$\$
\boldsymbol{\varepsilon}\_{i, t} = \boldsymbol{\Theta}^{\frac{1}{2}}
\boldsymbol{z}\_{i, t}, \quad \mathrm{with} \quad \boldsymbol{z}\_{i, t}
\sim \mathcal{N} \left( \boldsymbol{0}, \boldsymbol{I} \right) \$\$
where \\(\boldsymbol{z}\_{i, t}\\) is a vector of independent standard
normal random variables and \\( \left( \boldsymbol{\Theta}^{\frac{1}{2}}
\right) \left( \boldsymbol{\Theta}^{\frac{1}{2}} \right)^{\prime} =
\boldsymbol{\Theta} . \\)

The dynamic structure is given by \$\$ \mathrm{d} \boldsymbol{\eta}\_{i,
t} = \left( \boldsymbol{\iota} + \boldsymbol{\Phi}
\boldsymbol{\eta}\_{i, t} \right) \mathrm{d}t +
\boldsymbol{\Sigma}^{\frac{1}{2}} \mathrm{d} \boldsymbol{W}\_{i, t} \$\$
where \\(\boldsymbol{\iota}\\) is a term which is unobserved and
constant over time, \\(\boldsymbol{\Phi}\\) is the drift matrix which
represents the rate of change of the solution in the absence of any
random fluctuations, \\(\boldsymbol{\Sigma}\\) is the matrix of
volatility or randomness in the process, and
\\(\mathrm{d}\boldsymbol{W}\\) is a Wiener process or Brownian motion,
which represents random fluctuations.

### Type 1

The measurement model is given by \$\$ \boldsymbol{y}\_{i, t} =
\boldsymbol{\nu} + \boldsymbol{\Lambda} \boldsymbol{\eta}\_{i, t} +
\boldsymbol{\varepsilon}\_{i, t}, \quad \mathrm{with} \quad
\boldsymbol{\varepsilon}\_{i, t} \sim \mathcal{N} \left( \boldsymbol{0},
\boldsymbol{\Theta} \right) . \$\$

The dynamic structure is given by \$\$ \mathrm{d} \boldsymbol{\eta}\_{i,
t} = \left( \boldsymbol{\iota} + \boldsymbol{\Phi}
\boldsymbol{\eta}\_{i, t} \right) \mathrm{d}t + \boldsymbol{\Gamma}
\boldsymbol{x}\_{i, t} \mathrm{d}t + \boldsymbol{\Sigma}^{\frac{1}{2}}
\mathrm{d} \boldsymbol{W}\_{i, t} \$\$ where \\(\boldsymbol{x}\_{i,
t}\\) represents a vector of covariates at time \\(t\\) and individual
\\(i\\), and \\(\boldsymbol{\Gamma}\\) the coefficient matrix linking
the covariates to the latent variables.

The covariates enter the drift and are held constant over each interval
(zero-order hold): \\(\boldsymbol{x}\_{i, t}\\) drives the interval that
ends at occasion \\(t\\), as in the continuous-time state space models
of OpenMx and dynr. The exact discretization adds \\( \int\_{0}^{\Delta
t} \exp \left( \boldsymbol{\Phi} s \right) \mathrm{d} s \\;
\boldsymbol{\Gamma} \boldsymbol{x}\_{i, t} \\) to the latent variables
from the second occasion on, so \\(\boldsymbol{\Gamma}\\) is an effect
per unit of time. The initial latent variables have no covariate effect.
Some programs (for example, ctsem) instead treat time-dependent
predictors as impulses, which shift the latent variables at the occasion
itself.

### Type 2

The measurement model is given by \$\$ \boldsymbol{y}\_{i, t} =
\boldsymbol{\nu} + \boldsymbol{\Lambda} \boldsymbol{\eta}\_{i, t} +
\boldsymbol{\kappa} \boldsymbol{x}\_{i, t} +
\boldsymbol{\varepsilon}\_{i, t}, \quad \mathrm{with} \quad
\boldsymbol{\varepsilon}\_{i, t} \sim \mathcal{N} \left( \boldsymbol{0},
\boldsymbol{\Theta} \right) \$\$ where \\(\boldsymbol{\kappa}\\)
represents the coefficient matrix linking the covariates to the observed
variables.

The dynamic structure is given by \$\$ \mathrm{d} \boldsymbol{\eta}\_{i,
t} = \left( \boldsymbol{\iota} + \boldsymbol{\Phi}
\boldsymbol{\eta}\_{i, t} \right) \mathrm{d}t + \boldsymbol{\Gamma}
\boldsymbol{x}\_{i, t} \mathrm{d}t + \boldsymbol{\Sigma}^{\frac{1}{2}}
\mathrm{d} \boldsymbol{W}\_{i, t} . \$\$

### State Space Parameterization

The state space parameters as a function of the linear stochastic
differential equation model parameters are given by \$\$
\boldsymbol{\beta}\_{\Delta t\_{{l\_{i}}}} = \exp{ \left( \Delta t
\boldsymbol{\Phi} \right) } \$\$

\$\$ \boldsymbol{\alpha}\_{\Delta t\_{{l\_{i}}}} =
\boldsymbol{\Phi}^{-1} \left( \boldsymbol{\beta} - \boldsymbol{I}\_{p}
\right) \boldsymbol{\iota} \$\$

\$\$ \operatorname{vec} \left( \boldsymbol{\Psi}\_{\Delta t\_{{l\_{i}}}}
\right) = \left\[ \left( \boldsymbol{\Phi} \otimes \boldsymbol{I}\_{p}
\right) + \left( \boldsymbol{I}\_{p} \otimes \boldsymbol{\Phi} \right)
\right\]^{-1} \left\[ \exp \left( \left\[ \left( \boldsymbol{\Phi}
\otimes \boldsymbol{I}\_{p} \right) + \left( \boldsymbol{I}\_{p} \otimes
\boldsymbol{\Phi} \right) \right\] \Delta t \right) - \boldsymbol{I}\_{p
\times p} \right\] \operatorname{vec} \left( \boldsymbol{\Sigma} \right)
\$\$ where \\(p\\) is the number of latent variables and \\(\Delta t\\)
is the time interval. The inverses need not exist (for example, when
\\(\boldsymbol{\Phi}\\) is singular). The function computes the
integrals \$\$ \boldsymbol{\alpha}\_{\Delta t\_{{l\_{i}}}} =
\int\_{0}^{\Delta t} \exp \left( s \boldsymbol{\Phi} \right)
\boldsymbol{\iota} \\, \mathrm{d} s \quad \mathrm{and} \quad
\boldsymbol{\Psi}\_{\Delta t\_{{l\_{i}}}} = \int\_{0}^{\Delta t} \exp
\left( s \boldsymbol{\Phi} \right) \boldsymbol{\Sigma} \exp \left( s
\boldsymbol{\Phi}^{\prime} \right) \\, \mathrm{d} s , \$\$ which always
exist and equal the expressions above when the inverses exist.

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
[`SimSSMLinSDEIVary()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMLinSDEIVary.md)

## Author

Ivan Jacob Agaloos Pesigan

## Examples

``` r
# Prepare parameters --------------------------------------------------------
set.seed(42)
## number of individuals
n <- 5
## time points
time <- 50
delta_t <- 0.10
## dynamic structure
p <- 2
mu0 <- c(-3.0, 1.5)
sigma0 <- 0.001 * diag(p)
sigma0_l <- t(chol(sigma0))
iota <- c(0.317, 0.230)
phi <- matrix(
  data = c(
    -0.10,
    0.05,
    0.05,
    -0.10
  ),
  nrow = p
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
sigma_l <- t(chol(sigma))
## measurement model
k <- 2
nu <- rep(x = 0, times = k)
lambda <- diag(k)
theta <- 0.001 * diag(k)
theta_l <- t(chol(theta))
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
gamma <- diag(x = 0.10, nrow = p, ncol = j)
kappa <- diag(x = 0.10, nrow = k, ncol = j)

# Type 0 --------------------------------------------------------------------
ssm <- SimSSMLinSDEFixed(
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
ssm <- SimSSMLinSDEFixed(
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
ssm <- SimSSMLinSDEFixed(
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
