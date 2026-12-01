# Simulate Transition Matrices from the Multivariate Normal Distribution and Project to Stability

This function simulates random transition matrices from the multivariate
normal distribution then projects each draw to the stability region
using
[`ProjectToStability()`](https://jeksterslab.github.io/simStateSpace/reference/ProjectToStability.md).

## Usage

``` r
SimBetaN2(n, beta, vcov_beta_vec_l, margin = 0.98, tol = 1e-12)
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

  Double in \\((0, 1)\\). Target upper bound for the spectral radius
  (default = 0.98).

- tol:

  Small positive double added to the denominator in the scaling factor
  to avoid division by zero (default = 1e-12).

## Value

Returns a list of random transition matrices. The attribute `projected`
is a logical vector of length `n`: `TRUE` where the projection changed
the draw. See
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
[`SimBetaN()`](https://jeksterslab.github.io/simStateSpace/reference/SimBetaN.md),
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
SimBetaN2(n = n, beta = beta, vcov_beta_vec_l = vcov_beta_vec_l)
#> [[1]]
#>            [,1]       [,2]         [,3]
#> [1,]  0.6562202 0.01278668 -0.004606812
#> [2,]  0.4764830 0.66127056  0.047410820
#> [3,] -0.1008752 0.43554171  0.468480958
#> 
#> [[2]]
#>             [,1]      [,2]       [,3]
#> [1,]  0.67744813 0.0135752 0.01678295
#> [2,]  0.48650947 0.6579671 0.02820122
#> [3,] -0.02680103 0.3608199 0.46674696
#> 
#> [[3]]
#>             [,1]        [,2]        [,3]
#> [1,]  0.73459969 0.001005624 0.003636417
#> [2,]  0.47750262 0.587298025 0.031073621
#> [3,] -0.07381151 0.387028313 0.508873029
#> 
#> [[4]]
#>            [,1]         [,2]         [,3]
#> [1,]  0.6984292 -0.005263635 -0.019226482
#> [2,]  0.5287186  0.580231635  0.002510522
#> [3,] -0.1261414  0.396408946  0.498268519
#> 
#> [[5]]
#>            [,1]        [,2]       [,3]
#> [1,]  0.7645400 -0.02835031 0.04910160
#> [2,]  0.5183623  0.64434786 0.03270326
#> [3,] -0.1751285  0.38037485 0.42974203
#> 
#> [[6]]
#>             [,1]         [,2]       [,3]
#> [1,]  0.75525095 -0.001647339 0.02167895
#> [2,]  0.47476861  0.603968524 0.02732808
#> [3,] -0.07074636  0.405412760 0.44092574
#> 
#> [[7]]
#>            [,1]       [,2]        [,3]
#> [1,]  0.7056389 0.01102158 -0.02569933
#> [2,]  0.5316474 0.67022560 -0.03863293
#> [3,] -0.1322642 0.38703009  0.47777067
#> 
#> [[8]]
#>             [,1]       [,2]        [,3]
#> [1,]  0.67478058 0.04478732 -0.02901485
#> [2,]  0.51820484 0.59466238  0.01931165
#> [3,] -0.09648795 0.37522717  0.50152801
#> 
#> [[9]]
#>            [,1]        [,2]         [,3]
#> [1,]  0.7170593 -0.02313851  0.004310482
#> [2,]  0.5024040  0.55241511 -0.046891327
#> [3,] -0.1348272  0.41763175  0.514162408
#> 
#> [[10]]
#>             [,1]         [,2]          [,3]
#> [1,]  0.63248285 -0.004116493 -0.0004599583
#> [2,]  0.53078806  0.572661729  0.0539058532
#> [3,] -0.09691838  0.399589731  0.5074265974
#> 
#> attr(,"projected")
#>  [1] FALSE FALSE FALSE FALSE FALSE FALSE FALSE FALSE FALSE FALSE
```
