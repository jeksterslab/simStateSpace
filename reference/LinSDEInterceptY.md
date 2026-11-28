# Intercept from Steady-State Mean Vector for the Observed Variables in the Linear Stochastic Differential Equation Model

Computes the intercept vector of the measurement model in the linear
stochastic differential equation model from the steady-state mean
vectors of the observed and latent variables.

## Usage

``` r
LinSDEInterceptY(mean_y, mean_eta, lambda)
```

## Arguments

- mean_y:

  Numeric vector. Steady-state mean vector of the observed variables
  \\(\mathrm{Mean} \left( \boldsymbol{y} \right)\\).

- mean_eta:

  Numeric vector. Steady-state mean vector of the latent variables
  \\(\mathrm{Mean} \left( \boldsymbol{\eta} \right)\\).

- lambda:

  Numeric matrix. Factor loading matrix linking the latent variables to
  the observed variables (\\(\boldsymbol{\Lambda}\\)).

## Value

Returns a numeric vector.

## Details

The intercept vector for the observed variables in the linear stochastic
differential equation model \\(\boldsymbol{\nu}\\) is given by \$\$
\boldsymbol{\nu} = \mathrm{Mean} \left( \boldsymbol{y} \right) -
\boldsymbol{\Lambda} \mathrm{Mean} \left( \boldsymbol{\eta} \right) \$\$
where \\(\boldsymbol{\Lambda}\\) is the matrix of factor loadings,
\\(\mathrm{Mean} \left( \boldsymbol{y} \right)\\) is the steady-state
mean vector for the observed variables, and \\(\mathrm{Mean} \left(
\boldsymbol{\eta} \right)\\) is the steady-state mean vector for the
latent variables.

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
iota <- rep(x = 1, times = 3)
lambda <- diag(3)
nu <- rep(x = 1, times = 3)
mean_eta <- LinSDEMeanEta(
  phi = phi,
  iota = iota
)
mean_y <- LinSDEMeanY(
  nu = nu,
  lambda = lambda,
  mean_eta = mean_eta
)
LinSDEInterceptY(
  mean_y = mean_y,
  mean_eta = mean_eta,
  lambda = lambda
)
#> [1] 1 1 1
```
