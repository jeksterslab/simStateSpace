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
#>          [,1]     [,2]     [,3]
#> [1,] 0.988666 0.000000 0.000000
#> [2,] 0.000000 1.019745 0.000000
#> [3,] 0.000000 0.000000 1.008761
#> 
#> [[2]]
#>         [,1]     [,2]     [,3]
#> [1,] 1.02682 0.000000 0.000000
#> [2,] 0.00000 1.041622 0.000000
#> [3,] 0.00000 0.000000 1.029924
#> 
#> [[3]]
#>           [,1]     [,2]      [,3]
#> [1,] 0.9748926 0.000000 0.0000000
#> [2,] 0.0000000 1.037662 0.0000000
#> [3,] 0.0000000 0.000000 0.9818589
#> 
#> [[4]]
#>           [,1]      [,2]     [,3]
#> [1,] 0.9839876 0.0000000 0.000000
#> [2,] 0.0000000 0.9579473 0.000000
#> [3,] 0.0000000 0.0000000 1.002912
#> 
#> [[5]]
#>           [,1]      [,2]    [,3]
#> [1,] 0.9692902 0.0000000 0.00000
#> [2,] 0.0000000 0.9895781 0.00000
#> [3,] 0.0000000 0.0000000 0.94531
#> 
#> [[6]]
#>           [,1]      [,2]     [,3]
#> [1,] 0.9295634 0.0000000 0.000000
#> [2,] 0.0000000 0.9846987 0.000000
#> [3,] 0.0000000 0.0000000 1.047489
#> 
#> [[7]]
#>          [,1]     [,2]     [,3]
#> [1,] 1.059528 0.000000 0.000000
#> [2,] 0.000000 1.000654 0.000000
#> [3,] 0.000000 0.000000 1.006599
#> 
#> [[8]]
#>          [,1]     [,2]     [,3]
#> [1,] 1.018961 0.000000 0.000000
#> [2,] 0.000000 1.034873 0.000000
#> [3,] 0.000000 0.000000 1.024973
#> 
#> [[9]]
#>           [,1]     [,2]      [,3]
#> [1,] 0.9286775 0.000000 0.0000000
#> [2,] 0.0000000 1.012595 0.0000000
#> [3,] 0.0000000 0.000000 0.9977968
#> 
#> [[10]]
#>          [,1]      [,2]     [,3]
#> [1,] 1.028824 0.0000000 0.000000
#> [2,] 0.000000 0.9096426 0.000000
#> [3,] 0.000000 0.0000000 1.021352
#> 
```
