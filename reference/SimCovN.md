# Simulate Covariance Matrices from the Multivariate Normal Distribution

This function simulates random covariance matrices from the multivariate
normal distribution. The function ensures that the generated covariance
matrices are positive definite (an eigenvalue below `1e-8` is set to
`1e-8`).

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
#> [1,] 1.0070862 0.5198872 0.2880902
#> [2,] 0.5198872 1.0307835 0.3406704
#> [3,] 0.2880902 0.3406704 0.9897675
#> 
#> [[2]]
#>           [,1]      [,2]      [,3]
#> [1,] 0.9883953 0.5099953 0.3057216
#> [2,] 0.5099953 0.9848837 0.3584613
#> [3,] 0.3057216 0.3584613 0.9379726
#> 
#> [[3]]
#>           [,1]      [,2]      [,3]
#> [1,] 1.0405462 0.5327981 0.2748054
#> [2,] 0.5327981 0.9474947 0.3629997
#> [3,] 0.2748054 0.3629997 1.0260729
#> 
#> [[4]]
#>           [,1]      [,2]      [,3]
#> [1,] 0.9941499 0.4770062 0.2735003
#> [2,] 0.4770062 1.0096292 0.3818395
#> [3,] 0.2735003 0.3818395 0.9684983
#> 
#> [[5]]
#>           [,1]      [,2]      [,3]
#> [1,] 0.9905545 0.5322077 0.2753236
#> [2,] 0.5322077 0.9012284 0.4062140
#> [3,] 0.2753236 0.4062140 1.0261549
#> 
#> [[6]]
#>           [,1]      [,2]      [,3]
#> [1,] 0.9821355 0.5156182 0.2534371
#> [2,] 0.5156182 1.0134334 0.4298044
#> [3,] 0.2534371 0.4298044 0.9962461
#> 
#> [[7]]
#>           [,1]      [,2]      [,3]
#> [1,] 1.0138176 0.4911846 0.3127464
#> [2,] 0.4911846 0.9995794 0.4359138
#> [3,] 0.3127464 0.4359138 0.9912963
#> 
#> [[8]]
#>           [,1]      [,2]      [,3]
#> [1,] 0.9985636 0.4573136 0.3332683
#> [2,] 0.4573136 0.9749865 0.3920829
#> [3,] 0.3332683 0.3920829 0.9929679
#> 
#> [[9]]
#>           [,1]      [,2]      [,3]
#> [1,] 1.0027277 0.5433864 0.3075148
#> [2,] 0.5433864 0.9647532 0.4128227
#> [3,] 0.3075148 0.4128227 0.9921372
#> 
#> [[10]]
#>           [,1]      [,2]      [,3]
#> [1,] 0.9821799 0.5136964 0.2672602
#> [2,] 0.5136964 0.9763922 0.4074006
#> [3,] 0.2672602 0.4074006 0.9340824
#> 
```
