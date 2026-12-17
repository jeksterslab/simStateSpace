# Simulate Diagonal Covariance Matrices from the Multivariate Normal Distribution

This function simulates random diagonal covariance matrices from the
multivariate normal distribution. The function ensures that the
generated covariance matrices are positive definite (a variance below
`1e-8` is set to `1e-8`).

## Usage

``` r
SimCovDiagN(n, sigma_diag, vcov_sigma_diag_l)
```

## Arguments

- n:

  Positive integer. Number of replications.

- sigma_diag:

  Numeric vector. The diagonal elements (variances) of the covariance
  matrix (\\(\boldsymbol{\Sigma}\\)).

- vcov_sigma_diag_l:

  Numeric matrix. Cholesky factorization (`t(chol(vcov_sigma_diag))`) of
  the sampling variance-covariance matrix of the diagonal elements of
  \\(\boldsymbol{\Sigma}\\).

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
#>          [,1]    [,2]     [,3]
#> [1,] 1.035849 0.00000 0.000000
#> [2,] 0.000000 1.00246 0.000000
#> [3,] 0.000000 0.00000 1.021736
#> 
#> [[2]]
#>          [,1]      [,2]     [,3]
#> [1,] 1.057031 0.0000000 0.000000
#> [2,] 0.000000 0.9976155 0.000000
#> [3,] 0.000000 0.0000000 1.003001
#> 
#> [[3]]
#>          [,1]     [,2]     [,3]
#> [1,] 0.986429 0.000000 0.000000
#> [2,] 0.000000 1.000376 0.000000
#> [3,] 0.000000 0.000000 1.058312
#> 
#> [[4]]
#>           [,1]      [,2]     [,3]
#> [1,] 0.9765143 0.0000000 0.000000
#> [2,] 0.0000000 0.9935545 0.000000
#> [3,] 0.0000000 0.0000000 0.968227
#> 
#> [[5]]
#>           [,1]    [,2]      [,3]
#> [1,] 0.9703246 0.00000 0.0000000
#> [2,] 0.0000000 1.02534 0.0000000
#> [3,] 0.0000000 0.00000 0.9958873
#> 
#> [[6]]
#>           [,1]   [,2]      [,3]
#> [1,] 0.9770386 0.0000 0.0000000
#> [2,] 0.0000000 1.0265 0.0000000
#> [3,] 0.0000000 0.0000 0.9964771
#> 
#> [[7]]
#>           [,1]      [,2]     [,3]
#> [1,] 0.9677876 0.0000000 0.000000
#> [2,] 0.0000000 0.9985579 0.000000
#> [3,] 0.0000000 0.0000000 1.002457
#> 
#> [[8]]
#>           [,1]      [,2]     [,3]
#> [1,] 0.9863013 0.0000000 0.000000
#> [2,] 0.0000000 0.9345635 0.000000
#> [3,] 0.0000000 0.0000000 1.061965
#> 
#> [[9]]
#>          [,1]    [,2]      [,3]
#> [1,] 1.030178 0.00000 0.0000000
#> [2,] 0.000000 1.09204 0.0000000
#> [3,] 0.000000 0.00000 0.9966786
#> 
#> [[10]]
#>           [,1]      [,2]      [,3]
#> [1,] 0.9858219 0.0000000 0.0000000
#> [2,] 0.0000000 0.9549404 0.0000000
#> [3,] 0.0000000 0.0000000 0.9702723
#> 
```
