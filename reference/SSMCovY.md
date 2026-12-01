# Steady-State Covariance Matrix for the Observed Variables in the State Space Model

Computes the steady-state covariance matrix for the observed variables
in the state space model.

## Usage

``` r
SSMCovY(lambda, theta, cov_eta)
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
  variables in the state space model

## Value

Returns a numeric matrix.

## Details

The steady-state covariance matrix for the observed variables in the
state space model \\(\operatorname{Cov} \left( \boldsymbol{y} \right)\\)
is given by \$\$ \operatorname{Cov} \left( \boldsymbol{y} \right) =
\boldsymbol{\Lambda} \operatorname{Cov} \left( \boldsymbol{\eta} \right)
\boldsymbol{\Lambda}^{\prime} + \boldsymbol{\Theta} \$\$ where
\\(\boldsymbol{\Lambda}\\) is the matrix of factor loadings,
\\(\boldsymbol{\Theta}\\) is the covariance matrix of the measurement
error, and \\(\operatorname{Cov} \left( \boldsymbol{\eta} \right)\\) is
the steady-state covariance matrix for the latent variables.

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
psi <- 0.1 * diag(3)
lambda <- diag(3)
theta <- diag(3)
cov_eta <- SSMCovEta(
  beta = beta,
  psi = psi
)
SSMCovY(
  lambda = lambda,
  theta = theta,
  cov_eta = cov_eta
)
#>            [,1]      [,2]       [,3]
#> [1,] 1.19607843 0.1183232 0.02985385
#> [2,] 0.11832319 1.3437711 0.13818551
#> [3,] 0.02985385 0.1381855 1.26638284
```
