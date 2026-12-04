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
#>             [,1]        [,2]        [,3]
#> [1,]  0.68291703 -0.03347331 -0.02762574
#> [2,]  0.52451069  0.55261230  0.02002668
#> [3,] -0.07507391  0.39655781  0.50009545
#> 
#> [[2]]
#>            [,1]       [,2]         [,3]
#> [1,]  0.7087047 0.04318115 -0.005159937
#> [2,]  0.4635086 0.64648216 -0.007944806
#> [3,] -0.1417994 0.41072586  0.483021187
#> 
#> [[3]]
#>            [,1]        [,2]        [,3]
#> [1,]  0.7094161 0.005942495  0.01783876
#> [2,]  0.5051786 0.644406281 -0.03996628
#> [3,] -0.1658532 0.421688396  0.45851845
#> 
#> [[4]]
#>             [,1]         [,2]         [,3]
#> [1,]  0.72874016 -0.002808276  0.050867492
#> [2,]  0.52794821  0.611438415 -0.009559486
#> [3,] -0.09979823  0.435364111  0.565876785
#> 
#> [[5]]
#>            [,1]       [,2]        [,3]
#> [1,]  0.7123078 -0.0348724  0.04840225
#> [2,]  0.5361048  0.6484587 -0.02314305
#> [3,] -0.1559106  0.4591445  0.47093258
#> 
#> [[6]]
#>             [,1]       [,2]       [,3]
#> [1,]  0.72615597 0.01822254 0.04202551
#> [2,]  0.50670524 0.63542540 0.01963995
#> [3,] -0.09452109 0.40806798 0.49388830
#> 
#> [[7]]
#>            [,1]        [,2]        [,3]
#> [1,]  0.7183096 -0.02471466  0.04253335
#> [2,]  0.5248723  0.63743270 -0.01610339
#> [3,] -0.1145344  0.36998368  0.52227123
#> 
#> [[8]]
#>             [,1]        [,2]         [,3]
#> [1,]  0.67419073 0.002660289  0.004579728
#> [2,]  0.51276443 0.613468876 -0.041648373
#> [3,] -0.07709128 0.359896879  0.484140931
#> 
#> [[9]]
#>             [,1]        [,2]         [,3]
#> [1,]  0.69552305 -0.01907456 -0.006768055
#> [2,]  0.49633869  0.51879067 -0.033931935
#> [3,] -0.05027683  0.38139621  0.538132782
#> 
#> [[10]]
#>            [,1]        [,2]        [,3]
#> [1,]  0.7222012 -0.03570106 -0.02227783
#> [2,]  0.5202884  0.62682670 -0.01289571
#> [3,] -0.1271421  0.42739084  0.48028139
#> 
#> attr(,"draws")
#>  [1] 1 1 1 1 1 1 1 1 1 1
```
