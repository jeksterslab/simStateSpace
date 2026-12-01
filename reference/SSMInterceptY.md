# Intercept from Steady-State Mean Vector for the Observed Variables in the State Space Model

Computes the intercept vector of the measurement model in the state
space model from the steady-state mean vectors of the observed and
latent variables.

## Usage

``` r
SSMInterceptY(mean_y, mean_eta, lambda)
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

The intercept vector for the observed variables in the state space model
\\(\boldsymbol{\nu}\\) is given by \$\$ \boldsymbol{\nu} = \mathrm{Mean}
\left( \boldsymbol{y} \right) - \boldsymbol{\Lambda} \mathrm{Mean}
\left( \boldsymbol{\eta} \right) \$\$ where \\(\boldsymbol{\Lambda}\\)
is the matrix of factor loadings, \\(\mathrm{Mean} \left( \boldsymbol{y}
\right)\\) is the steady-state mean vector for the observed variables,
and \\(\mathrm{Mean} \left( \boldsymbol{\eta} \right)\\) is the
steady-state mean vector for the latent variables.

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
[`SimSSMIVary()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMIVary.md),
[`SpectralRadius()`](https://jeksterslab.github.io/simStateSpace/reference/SpectralRadius.md)

## Author

Ivan Jacob Agaloos Pesigan

## Examples

``` r
beta <- matrix(
  data = c(
    0.7, 0.5, -0.1,
    0.0, 0.6, 0.4,
    0.0, 0.0, 0.5
  ),
  nrow = 3
)
alpha <- rep(x = 1, times = 3)
lambda <- diag(3)
nu <- rep(x = 1, times = 3)
mean_eta <- SSMMeanEta(
  beta = beta,
  alpha = alpha
)
mean_y <- SSMMeanY(
  nu = nu,
  lambda = lambda,
  mean_eta = mean_eta
)
SSMInterceptY(
  mean_y = mean_y,
  mean_eta = mean_eta,
  lambda = lambda
)
#> [1] 1 1 1
```
