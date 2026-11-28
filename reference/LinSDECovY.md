# Steady-State Covariance Matrix for the Observed Variables in the Linear Stochastic Differential Equation Model

Computes the steady-state covariance matrix for the observed variables
in the linear stochastic differential equation model.

## Usage

``` r
LinSDECovY(lambda, theta, cov_eta)
```

## Arguments

- lambda:

  Numeric matrix. Factor loading matrix linking the latent variables to
  the observed variables (\\(\boldsymbol{\Lambda}\\)).

- theta:

  Numeric matrix. The covariance matrix of the measurement error
  (\\(\boldsymbol{\Theta}\\)).

- cov_eta:

  Numeric matrix. The steady-state covariance matrix for the latent
  variables in the linear stochastic differential equation model

## Value

Returns a numeric matrix.

## Details

The steady-state covariance matrix for the observed variables in the
linear stochastic differential equation model \\(\operatorname{Cov}
\left( \boldsymbol{y} \right)\\) is given by \$\$ \operatorname{Cov}
\left( \boldsymbol{y} \right) = \boldsymbol{\Lambda} \operatorname{Cov}
\left( \boldsymbol{\eta} \right) \boldsymbol{\Lambda}^{\prime} +
\boldsymbol{\Theta} \$\$ where \\(\boldsymbol{\Lambda}\\) is the matrix
of factor loadings, \\(\boldsymbol{\Theta}\\) is the covariance matrix
of the measurement error, and \\(\operatorname{Cov} \left(
\boldsymbol{\eta} \right)\\) is the steady-state covariance matrix for
the latent variables.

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
[`LinSDEInterceptEta()`](https://jeksterslab.github.io/simStateSpace/reference/LinSDEInterceptEta.md),
[`LinSDEInterceptY()`](https://jeksterslab.github.io/simStateSpace/reference/LinSDEInterceptY.md),
[`LinSDEMeanEta()`](https://jeksterslab.github.io/simStateSpace/reference/LinSDEMeanEta.md),
[`LinSDEMeanY()`](https://jeksterslab.github.io/simStateSpace/reference/LinSDEMeanY.md),
[`LogMat()`](https://jeksterslab.github.io/simStateSpace/reference/LogMat.md),
[`ProjectToHurwitz()`](https://jeksterslab.github.io/simStateSpace/reference/ProjectToHurwitz.md),
[`SimPhiN()`](https://jeksterslab.github.io/simStateSpace/reference/SimPhiN.md),
[`SimPhiN2()`](https://jeksterslab.github.io/simStateSpace/reference/SimPhiN2.md),
[`SimPhiNCovariate()`](https://jeksterslab.github.io/simStateSpace/reference/SimPhiNCovariate.md),
[`SimSSMLinSDEFixed()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMLinSDEFixed.md),
[`SimSSMLinSDEIVary()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMLinSDEIVary.md)

## Author

Ivan Jacob Agaloos Pesigan

## Examples

``` r
phi <- matrix(
  data = c(
    -0.357, 0.771, -0.450,
    0.0, -0.511, 0.729,
    0.0, 0.0, -0.693
  ),
  nrow = 3
)
sigma <- matrix(
  data = c(
    0.24455556, 0.02201587, -0.05004762,
    0.02201587, 0.07067800, 0.01539456,
    -0.05004762, 0.01539456, 0.07553061
  ),
  nrow = 3
)
lambda <- diag(3)
theta <- diag(3)
cov_eta <- LinSDECovEta(
  phi = phi,
  sigma = sigma
)
LinSDECovY(
  lambda = lambda,
  theta = theta,
  cov_eta = cov_eta
)
#>           [,1]      [,2]      [,3]
#> [1,] 1.3425148 0.3296023 0.0343817
#> [2,] 0.3296023 1.5664625 0.2545955
#> [3,] 0.0343817 0.2545955 1.2999909
```
