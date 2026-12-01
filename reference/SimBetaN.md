# Simulate Transition Matrices from the Multivariate Normal Distribution

This function simulates random transition matrices from the multivariate
normal distribution. The function ensures that the generated transition
matrices are stationary using
[`TestStationarity()`](https://jeksterslab.github.io/simStateSpace/reference/TestStationarity.md)
with a rejection sampling approach.

## Usage

``` r
SimBetaN(
  n,
  beta,
  vcov_beta_vec_l,
  margin = 1,
  beta_lbound = NULL,
  beta_ubound = NULL,
  bound = FALSE,
  max_iter = 100000L
)
```

## Arguments

- n:

  Positive integer. Number of replications.

- beta:

  Numeric matrix. The transition matrix (\\(\boldsymbol{\beta}\\)).

- vcov_beta_vec_l:

  Numeric matrix. Cholesky factorization (`t(chol(vcov_beta_vec))`) of
  the sampling variance-covariance matrix of \\(\operatorname{vec}
  \left( \boldsymbol{\beta} \right)\\).

- margin:

  Numeric scalar specifying the stationarity threshold. Values less than
  1 indicate stricter stationarity criteria.

- beta_lbound:

  Optional numeric matrix of same dim as `beta`. Use NA for no lower
  bound.

- beta_ubound:

  Optional numeric matrix of same dim as `beta`. Use NA for no upper
  bound.

- bound:

  Logical; if TRUE, resample until all elements respect bounds (NA
  bounds ignored).

- max_iter:

  Safety cap on resampling attempts per draw.

## Value

Returns a list of random transition matrices. The attribute `draws` is
an integer vector of length `n`: the number of draws made for each
accepted matrix (1 means accepted on the first draw). See
[`RealizedMoments()`](https://jeksterslab.github.io/simStateSpace/reference/RealizedMoments.md).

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
n <- 10
beta <- matrix(
  data = c(
    0.7, 0.5, -0.1,
    0.0, 0.6, 0.4,
    0, 0, 0.5
  ),
  nrow = 3
)
vcov_beta_vec_l <- t(chol(0.001 * diag(9)))
SimBetaN(n = n, beta = beta, vcov_beta_vec_l = vcov_beta_vec_l)
#> [[1]]
#>             [,1]       [,2]        [,3]
#> [1,]  0.68771877 0.01529503 -0.03853408
#> [2,]  0.51514162 0.58025273  0.02331953
#> [3,] -0.05886863 0.44476479  0.53322061
#> 
#> [[2]]
#>             [,1]        [,2]         [,3]
#> [1,]  0.68762677 0.003677029  0.006470863
#> [2,]  0.46233073 0.604456953 -0.001431174
#> [3,] -0.04809528 0.410109339  0.512890981
#> 
#> [[3]]
#>            [,1]       [,2]       [,3]
#> [1,]  0.7192266 0.04304576 0.06347684
#> [2,]  0.4331642 0.58056744 0.01748298
#> [3,] -0.1358967 0.36489044 0.53276032
#> 
#> [[4]]
#>             [,1]        [,2]        [,3]
#> [1,]  0.71259190 -0.01062661 -0.05229273
#> [2,]  0.50823301  0.59279070  0.04442567
#> [3,] -0.08977266  0.38941107  0.42510611
#> 
#> [[5]]
#>             [,1]       [,2]        [,3]
#> [1,]  0.68055108 0.01329648  0.01095987
#> [2,]  0.49288164 0.63150506 -0.05210203
#> [3,] -0.06738238 0.49182068  0.53753039
#> 
#> [[6]]
#>            [,1]       [,2]        [,3]
#> [1,]  0.6935690 0.00886487 -0.02504114
#> [2,]  0.5566336 0.57316163 -0.03119529
#> [3,] -0.1499265 0.42466421  0.57748966
#> 
#> [[7]]
#>             [,1]        [,2]        [,3]
#> [1,]  0.67530097 -0.01652555 -0.05465514
#> [2,]  0.50877858  0.55536300 -0.02985395
#> [3,] -0.06476638  0.38590955  0.49304549
#> 
#> [[8]]
#>             [,1]       [,2]       [,3]
#> [1,]  0.68951118 0.02428844 0.02755518
#> [2,]  0.52668221 0.63905623 0.02193250
#> [3,] -0.08630628 0.38450966 0.43416979
#> 
#> [[9]]
#>             [,1]        [,2]        [,3]
#> [1,]  0.68308053 -0.02415992 -0.03145991
#> [2,]  0.49242217  0.60995106 -0.04080835
#> [3,] -0.09448656  0.42189637  0.50079180
#> 
#> [[10]]
#>             [,1]       [,2]         [,3]
#> [1,]  0.72028671 0.03005411 -0.002943734
#> [2,]  0.51090090 0.58540143 -0.004268115
#> [3,] -0.05252206 0.36282834  0.535405023
#> 
#> attr(,"draws")
#>  [1] 1 1 1 1 1 1 1 1 1 1
```
