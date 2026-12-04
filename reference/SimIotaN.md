# Simulate Intercept Vectors in a Continuous-Time Vector Autoregressive Model from the Multivariate Normal Distribution

This function simulates random intercept vectors in a continuous-time
vector autoregressive model from the multivariate normal distribution.

## Usage

``` r
SimIotaN(n, iota, vcov_iota_l)
```

## Arguments

- n:

  Positive integer. Number of replications.

- iota:

  Numeric vector. Intercept (\\(\boldsymbol{\iota}\\)).

- vcov_iota_l:

  Numeric matrix. Cholesky factorization (`t(chol(vcov_iota))`) of the
  sampling variance-covariance matrix of \\(\boldsymbol{\iota}\\).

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
n <- 10
iota <- c(0, 0, 0)
vcov_iota_l <- t(chol(0.001 * diag(3)))
SimIotaN(n = n, iota = iota, vcov_iota_l = vcov_iota_l)
#> [[1]]
#> [1] -0.02230362 -0.01507908 -0.05836600
#> 
#> [[2]]
#> [1]  0.033269990  0.042374241 -0.005054023
#> 
#> [[3]]
#> [1]  0.01673438 -0.01271369  0.03685344
#> 
#> [[4]]
#> [1] -0.005113167 -0.027363709 -0.004462317
#> 
#> [[5]]
#> [1]  0.003968755 -0.046829757  0.002317880
#> 
#> [[6]]
#> [1] 0.01175786 0.04874184 0.02178016
#> 
#> [[7]]
#> [1] -0.03551460 -0.04150888  0.01295689
#> 
#> [[8]]
#> [1]  0.013294536 -0.007117026  0.012272565
#> 
#> [[9]]
#> [1]  0.01910820 -0.01906126 -0.04147129
#> 
#> [[10]]
#> [1]  0.026771411 -0.027998413  0.003429292
#> 
```
