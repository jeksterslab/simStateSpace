# Simulate Covariance Matrices from the Multivariate Normal Distribution

This function simulates random covariance matrices from the multivariate
normal distribution. The function ensures that the generated covariance
matrices are positive semi-definite.

## Usage

``` r
SimCovN(n, sigma, vcov_sigma_vech_l)
```

## Arguments

- n:

  Positive integer. Number of replications.

- sigma:

  Numeric matrix. The covariance matrix (\\(\boldsymbol{\Sigma}\\)).

- vcov_sigma_vech_l:

  Numeric matrix. Cholesky factorization (`t(chol(vcov_sigma_vech))`) of
  the sampling variance-covariance matrix of \\(\operatorname{vech}
  \left( \boldsymbol{\Sigma} \right)\\).

## Value

Returns a list of random covariance matrices.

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
sigma <- matrix(
  data = c(
    1.0, 0.5, 0.3,
    0.5, 1.0, 0.4,
    0.3, 0.4, 1.0
  ),
  nrow = 3
)
vcov_sigma_vech_l <- t(
  chol(
    0.001 * diag(3 * (3 + 1) / 2)
  )
)
SimCovN(
  n = n,
  sigma = sigma,
  vcov_sigma_vech_l = vcov_sigma_vech_l
)
#> [[1]]
#>           [,1]      [,2]      [,3]
#> [1,] 1.0340159 0.5202086 0.2741359
#> [2,] 0.5202086 1.0507611 0.4045171
#> [3,] 0.2741359 0.4045171 0.9958774
#> 
#> [[2]]
#>           [,1]      [,2]      [,3]
#> [1,] 1.0200759 0.4877448 0.3597917
#> [2,] 0.4877448 0.9701525 0.3707972
#> [3,] 0.3597917 0.3707972 1.0326171
#> 
#> [[3]]
#>           [,1]      [,2]      [,3]
#> [1,] 1.0383747 0.4908699 0.2866199
#> [2,] 0.4908699 0.9974462 0.4298969
#> [3,] 0.2866199 0.4298969 0.9955516
#> 
#> [[4]]
#>           [,1]      [,2]      [,3]
#> [1,] 0.9990339 0.4897413 0.3396896
#> [2,] 0.4897413 1.0530189 0.3873422
#> [3,] 0.3396896 0.3873422 1.0036759
#> 
#> [[5]]
#>           [,1]      [,2]      [,3]
#> [1,] 0.9969990 0.5050593 0.2730090
#> [2,] 0.5050593 1.0367562 0.3620969
#> [3,] 0.2730090 0.3620969 0.9915605
#> 
#> [[6]]
#>           [,1]      [,2]      [,3]
#> [1,] 1.0740433 0.5241814 0.3118172
#> [2,] 0.5241814 0.9617823 0.3938726
#> [3,] 0.3118172 0.3938726 0.9716770
#> 
#> [[7]]
#>           [,1]      [,2]      [,3]
#> [1,] 1.0136761 0.4222889 0.3475189
#> [2,] 0.4222889 1.0046329 0.4113372
#> [3,] 0.3475189 0.4113372 0.9903518
#> 
#> [[8]]
#>           [,1]      [,2]      [,3]
#> [1,] 1.0066166 0.5092234 0.3125143
#> [2,] 0.5092234 1.0037068 0.3930430
#> [3,] 0.3125143 0.3930430 1.0266312
#> 
#> [[9]]
#>           [,1]      [,2]      [,3]
#> [1,] 0.9629384 0.4962089 0.3087139
#> [2,] 0.4962089 0.9658952 0.3855519
#> [3,] 0.3087139 0.3855519 0.9997265
#> 
#> [[10]]
#>           [,1]      [,2]      [,3]
#> [1,] 0.9564907 0.5402182 0.3256360
#> [2,] 0.5402182 1.0067313 0.3602666
#> [3,] 0.3256360 0.3602666 0.9972458
#> 
```
