# Simulate Diagonal Covariance Matrices from the Multivariate Normal Distribution

This function simulates random diagonal covariance matrices from the
multivariate normal distribution. The function ensures that the
generated covariance matrices are positive semi-definite.

## Usage

``` r
SimCovDiagN(n, sigma_diag, vcov_sigma_diag_l)
```

## Arguments

- n:

  Positive integer. Number of replications.

- sigma_diag:

  Numeric matrix. The covariance matrix (\\(\boldsymbol{\Sigma}\\)).

- vcov_sigma_diag_l:

  Numeric matrix. Cholesky factorization (`t(chol(vcov_sigma_vech))`) of
  the sampling variance-covariance matrix of \\(\operatorname{vech}
  \left( \boldsymbol{\Sigma} \right)\\).

## Value

Returns a list of random diagonal covariance matrices.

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
n <- 10
sigma_diag <- c(1, 1, 1)
vcov_sigma_diag_l <- t(chol(0.001 * diag(3)))
SimCovDiagN(
  n = n,
  sigma_diag = sigma_diag,
  vcov_sigma_diag_l = vcov_sigma_diag_l
)
#> [[1]]
#>          [,1]     [,2]      [,3]
#> [1,] 0.970765 0.000000 0.0000000
#> [2,] 0.000000 1.050223 0.0000000
#> [3,] 0.000000 0.000000 0.9900918
#> 
#> [[2]]
#>           [,1]      [,2]     [,3]
#> [1,] 0.9985602 0.0000000 0.000000
#> [2,] 0.0000000 0.9994986 0.000000
#> [3,] 0.0000000 0.0000000 1.042233
#> 
#> [[3]]
#>           [,1]     [,2]     [,3]
#> [1,] 0.9841158 0.000000 0.000000
#> [2,] 0.0000000 1.009581 0.000000
#> [3,] 0.0000000 0.000000 1.045039
#> 
#> [[4]]
#>          [,1]     [,2]     [,3]
#> [1,] 1.021153 0.000000 0.000000
#> [2,] 0.000000 1.035666 0.000000
#> [3,] 0.000000 0.000000 1.012305
#> 
#> [[5]]
#>          [,1]      [,2]     [,3]
#> [1,] 1.021294 0.0000000 0.000000
#> [2,] 0.000000 0.9269537 0.000000
#> [3,] 0.000000 0.0000000 1.021044
#> 
#> [[6]]
#>           [,1]     [,2]     [,3]
#> [1,] 0.9835785 0.000000 0.000000
#> [2,] 0.0000000 0.984337 0.000000
#> [3,] 0.0000000 0.000000 1.036863
#> 
#> [[7]]
#>          [,1]      [,2]      [,3]
#> [1,] 1.018518 0.0000000 0.0000000
#> [2,] 0.000000 0.9934879 0.0000000
#> [3,] 0.000000 0.0000000 0.9707843
#> 
#> [[8]]
#>          [,1]      [,2]      [,3]
#> [1,] 1.056999 0.0000000 0.0000000
#> [2,] 0.000000 0.9223907 0.0000000
#> [3,] 0.000000 0.0000000 0.9980551
#> 
#> [[9]]
#>           [,1]      [,2]      [,3]
#> [1,] 0.9762048 0.0000000 0.0000000
#> [2,] 0.0000000 0.9966452 0.0000000
#> [3,] 0.0000000 0.0000000 0.9993868
#> 
#> [[10]]
#>           [,1]     [,2]     [,3]
#> [1,] 0.9780251 0.000000 0.000000
#> [2,] 0.0000000 1.011356 0.000000
#> [3,] 0.0000000 0.000000 1.059945
#> 
```
