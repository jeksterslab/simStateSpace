# Simulate Intercept Vectors in a Discrete-Time Vector Autoregressive Model from the Multivariate Normal Distribution

This function simulates random intercept vectors in a discrete-time
vector autoregressive model from the multivariate normal distribution.

## Usage

``` r
SimNuN(n, nu, vcov_nu_l)
```

## Arguments

- n:

  Positive integer. Number of replications.

- nu:

  Numeric vector. Intercept (\\(\boldsymbol{\nu}\\)).

- vcov_nu_l:

  Numeric matrix. Cholesky factorization (`t(chol(vcov_nu))`) of the
  sampling variance-covariance matrix of \\(\boldsymbol{\nu}\\).

## Value

Returns a list of random intercept vectors.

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
[`SimSSMFixed()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMFixed.md),
[`SimSSMIVary()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMIVary.md),
[`SpectralRadius()`](https://jeksterslab.github.io/simStateSpace/reference/SpectralRadius.md)

## Author

Ivan Jacob Agaloos Pesigan

## Examples

``` r
n <- 10
nu <- c(0, 0, 0)
vcov_nu_l <- t(chol(0.001 * diag(3)))
SimNuN(n = n, nu = nu, vcov_nu_l = vcov_nu_l)
#> [[1]]
#> [1] -0.011720211 -0.031040097  0.004280607
#> 
#> [[2]]
#> [1] -0.026486956 -0.008851063 -0.006454686
#> 
#> [[3]]
#> [1]  0.02902849 -0.02463361  0.05676259
#> 
#> [[4]]
#> [1] -0.04508425  0.05182929  0.01938589
#> 
#> [[5]]
#> [1] -0.016216598  0.038275262  0.008498256
#> 
#> [[6]]
#> [1] -0.005242765 -0.027427098  0.020302826
#> 
#> [[7]]
#> [1] -0.01810247  0.02936134  0.02974416
#> 
#> [[8]]
#> [1]  0.02067967 -0.03890979  0.07705305
#> 
#> [[9]]
#> [1]  0.0103744237  0.0405377025 -0.0003320192
#> 
#> [[10]]
#> [1] -0.02730113  0.07418937 -0.01491791
#> 
```
