# Pseudo-True Values of a Fitted Model

This function fits a model by normal-theory maximum likelihood to the
exact implied moments of a generating model, with no sampling error. The
estimates are the pseudo-true values: the values the fitted model's
estimates converge to when the data come from the generating model. The
function also returns the pulse responses of both models, their
difference (the mismatch), and the population fit of the fitted model.

## Usage

``` r
SSMPseudoTrue(
  x,
  fit,
  time,
  lag = 1:3,
  std = FALSE,
  stationary = FALSE,
  control = list()
)
```

## Arguments

- x:

  Generating model: the result of a translator such as
  [`RICLPM2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/RICLPM2SSM.md).

- fit:

  Fitted model: the result of a translator, whose arguments are the
  starting values.

- time:

  Positive integer. Number of occasions (at least 2).

- lag:

  Positive integer vector. Lags of the pulse responses.

- std:

  Logical. If `TRUE`, standardize the pulse responses; every dynamic
  state of `x` needs a positive variance.

- stationary:

  Logical. If `TRUE`, the fitted model's dynamic states start at their
  stationary distribution. If `FALSE` (default), their covariance matrix
  at the first occasion is free.

- control:

  List. Control arguments of
  [`stats::nlminb()`](https://rdrr.io/r/stats/nlminb.html).

## Value

Returns an object of class `ssmpseudotrue`, a list with the elements

- `fit`: the fitted model at the pseudo-true values (a translator's
  result);

- `start`: the starting values (`fit$par` as given);

- `discrepancy`: the minimum \\(F^{\ast}\\);

- `npar`: the number of free parameters;

- `df`: degrees of freedom;

- `rmsea`: population root mean square error of approximation;

- `pulse`: data frame of `lag`, `from`, `to`, `tau`, `theta_star`, and
  `mismatch`;

- `power`: a function of `n` (sample size) and `alpha` (significance
  level, default 0.05) that returns the power of the likelihood ratio
  test of the fitted model;

- `converged`: `TRUE` when
  [`stats::nlminb()`](https://rdrr.io/r/stats/nlminb.html) converged
  (code 0), or when the minimum discrepancy is below `1e-10`:
  \\(F^{\ast}\\) is non-negative, so a value at zero is the global
  minimum (an exact fit), whatever the optimizer's stopping code;
  `FALSE` when the fitted model has no finite discrepancy;

- `optim`: the result of
  [`stats::nlminb()`](https://rdrr.io/r/stats/nlminb.html).

## Details

The generating model `x` gives the wide-format mean vector
\\(\mathbf{m}\\) and covariance matrix \\(\mathbf{S}\\) of the observed
variables over `time` occasions
([`SSMMomentsWide()`](https://jeksterslab.github.io/simStateSpace/reference/SSMMomentsWide.md)).
The fitted model's parameters \\(\boldsymbol{\theta}\\) minimize the
discrepancy \$\$ F \left( \boldsymbol{\theta} \right) = \log \left\|
\boldsymbol{\Sigma} (\boldsymbol{\theta}) \right\| + \mathrm{tr} \left(
\mathbf{S} \boldsymbol{\Sigma} (\boldsymbol{\theta})^{-1} \right) - \log
\left\| \mathbf{S} \right\| - p + \left( \mathbf{m} - \boldsymbol{\mu}
(\boldsymbol{\theta}) \right)^{\prime} \boldsymbol{\Sigma}
(\boldsymbol{\theta})^{-1} \left( \mathbf{m} - \boldsymbol{\mu}
(\boldsymbol{\theta}) \right), \$\$ with
[`stats::nlminb()`](https://rdrr.io/r/stats/nlminb.html).
\\(\mathbf{S}\\) must be positive definite; the function stops when it
is not (for example, a generating model without process noise and
measurement error). The fitted model is a translator's result (`fit`),
whose arguments are the starting values. Every nonzero element of a
numeric argument is free; a zero fixes it at zero (for example, a
cross-lagged effect fixed at zero). So give every parameter to be
estimated a nonzero starting value: a diagonal starting covariance
matrix holds the covariances at zero. Covariance matrices are estimated
through their Cholesky factors (`*_l`), with diagonals bounded at zero,
so that every covariance matrix stays positive semidefinite (constrained
maximum likelihood). By default (`stationary = FALSE`), the covariance
matrix of the dynamic states at the first occasion is free
(`sigma0_dyn_l`), starting from its stationary value; with
`stationary = TRUE`, it is the stationary covariance matrix implied by
the other parameters.

The population root mean square error of approximation is
\\(\sqrt{F^{\ast} / \mathrm{df}}\\), and the power of the likelihood
ratio test of the fitted model at sample size \\(n\\) uses the
noncentrality \\(n F^{\ast}\\) (as lavaan's normal likelihood), where
\\(F^{\ast}\\) is the minimum. The pulse responses
([`SSMPulse()`](https://jeksterslab.github.io/simStateSpace/reference/SSMPulse.md))
are compared by variable: `tau` from the generating model, `theta_star`
from the fitted model, and `mismatch = theta_star - tau`. With
`std = TRUE`, both are standardized by the standard deviations of the
generating model's dynamic states.

## See also

Other Population Value Functions:
[`SSMMomentsWide()`](https://jeksterslab.github.io/simStateSpace/reference/SSMMomentsWide.md),
[`SSMPulse()`](https://jeksterslab.github.io/simStateSpace/reference/SSMPulse.md),
[`print.ssmpseudotrue()`](https://jeksterslab.github.io/simStateSpace/reference/print.ssmpseudotrue.md)

## Examples

``` r
# RI-CLPM generating model; CLPM fitted
x <- RICLPM2SSM(
  mu = c(0, 0),
  sigma_trait_l = t(chol(matrix(data = c(1, 0.5, 0.5, 1), nrow = 2))),
  beta = matrix(data = c(0.5, 0.2, 0.1, 0.5), nrow = 2),
  psi_l = t(chol(matrix(data = c(0.5, 0.1, 0.1, 0.5), nrow = 2)))
)
fit <- CLPM2SSM(
  mu = c(0.1, 0.1),
  beta = matrix(data = c(0.5, 0.2, 0.1, 0.5), nrow = 2),
  psi_l = t(chol(matrix(data = c(0.5, 0.1, 0.1, 0.5), nrow = 2)))
)
out <- SSMPseudoTrue(x = x, fit = fit, time = 4)
out
#> 
#> Pseudo-true values of the model: clpm 
#> 
#> Discrepancy: 0.1491  Free parameters: 12  df: 32  RMSEA: 0.0683  Converged: FALSE 
#> 
#> Pulse responses (generating `tau`, fitted `theta_star`):
#>  lag from to   tau theta_star mismatch
#>    1   y1 y1 0.500     0.7807   0.2807
#>    1   y1 y2 0.200     0.1070  -0.0930
#>    1   y2 y1 0.100     0.0600  -0.0400
#>    1   y2 y2 0.500     0.7656   0.2656
#>    2   y1 y1 0.270     0.6159   0.3459
#>    2   y1 y2 0.200     0.1655  -0.0345
#>    2   y2 y1 0.100     0.0927  -0.0073
#>    2   y2 y2 0.270     0.5926   0.3226
#>    3   y1 y1 0.155     0.4908   0.3358
#>    3   y1 y2 0.154     0.1927   0.0387
#>    3   y2 y1 0.077     0.1079   0.0309
#>    3   y2 y2 0.155     0.4636   0.3086
#> 
#> State space form of the model: clpm 
#> 
#> States: process_1, process_2 
#> Dynamic states: process_1, process_2 
#> 
#> mu0
#> process_1 process_2 
#>         0         0 
#> 
#> sigma0_l
#>           process_1 process_2
#> process_1    1.3098    0.0000
#> process_2    0.6020    1.1914
#> 
#> alpha
#> process_1 process_2 
#>         0         0 
#> 
#> beta
#>           process_1 process_2
#> process_1    0.7807    0.0600
#> process_2    0.1070    0.7656
#> 
#> psi_l
#>           process_1 process_2
#> process_1    0.7679    0.0000
#> process_2    0.1133    0.7587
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
out$power(n = c(100, 250, 500))
#> [1] 0.4958962 0.9559235 0.9999435
```
