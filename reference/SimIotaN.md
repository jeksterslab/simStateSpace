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
#> [1] 0.01854302 0.04752510 0.10891773
#> 
#> [[2]]
#> [1] -0.001112522  0.011419870  0.021296500
#> 
#> [[3]]
#> [1]  0.0001880568 -0.0254260549  0.0073114955
#> 
#> [[4]]
#> [1] 0.0106630163 0.0007951237 0.0483638530
#> 
#> [[5]]
#> [1]  0.03895627  0.01945489 -0.04111851
#> 
#> [[6]]
#> [1]  0.037935872 -0.004766437  0.013510904
#> 
#> [[7]]
#> [1] 0.02954862 0.04305909 0.02114061
#> 
#> [[8]]
#> [1] 0.008611313 0.035027771 0.017578026
#> 
#> [[9]]
#> [1] -0.01612411  0.05248648 -0.06911157
#> 
#> [[10]]
#> [1] 0.062837536 0.004901415 0.042171823
#> 
```
