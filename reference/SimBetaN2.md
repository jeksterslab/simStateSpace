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
#>             [,1]       [,2]         [,3]
#> [1,]  0.70259648 0.02751969  0.036300462
#> [2,]  0.46841876 0.63222177 -0.005900367
#> [3,] -0.07106787 0.40143164  0.462299265
#> 
#> [[2]]
#>            [,1]        [,2]         [,3]
#> [1,]  0.7162597 -0.02683514 -0.005629614
#> [2,]  0.4994642  0.61844229 -0.015109856
#> [3,] -0.1276427  0.46578584  0.494459906
#> 
#> [[3]]
#>             [,1]       [,2]        [,3]
#> [1,]  0.73024270 0.03039132 0.001617399
#> [2,]  0.44057826 0.59875116 0.017345113
#> [3,] -0.09632984 0.35903078 0.482616190
#> 
#> [[4]]
#>            [,1]        [,2]         [,3]
#> [1,]  0.6817731 -0.03150897 -0.023036320
#> [2,]  0.4702859  0.64637771  0.003273416
#> [3,] -0.1137589  0.33320086  0.589136976
#> 
#> [[5]]
#>            [,1]       [,2]         [,3]
#> [1,]  0.6933140 0.02249877 -0.054883160
#> [2,]  0.4931198 0.58246624  0.007327185
#> [3,] -0.1000371 0.36704494  0.468912262
#> 
#> [[6]]
#>             [,1]        [,2]          [,3]
#> [1,]  0.73680045 -0.02072677  2.443120e-06
#> [2,]  0.56145207  0.59556745 -3.551577e-02
#> [3,] -0.08817831  0.41045651  5.117323e-01
#> 
#> [[7]]
#>            [,1]        [,2]        [,3]
#> [1,]  0.6860647 -0.03484864 -0.05275116
#> [2,]  0.5109332  0.62457932 -0.02808434
#> [3,] -0.1044675  0.38958138  0.48863841
#> 
#> [[8]]
#>            [,1]        [,2]         [,3]
#> [1,]  0.6984631 -0.03061057 -0.001591973
#> [2,]  0.4798373  0.59970006 -0.004664756
#> [3,] -0.1159774  0.38770837  0.520089201
#> 
#> [[9]]
#>            [,1]        [,2]        [,3]
#> [1,]  0.6507510 -0.02034681 -0.02611228
#> [2,]  0.4697302  0.64513113 -0.08917129
#> [3,] -0.1083106  0.41807813  0.48592999
#> 
#> [[10]]
#>            [,1]       [,2]        [,3]
#> [1,]  0.6889739 -0.0369639 -0.04150036
#> [2,]  0.4651128  0.5997816  0.03129953
#> [3,] -0.1344780  0.3712990  0.45939910
#> 
#> attr(,"projected")
#>  [1] FALSE FALSE FALSE FALSE FALSE FALSE FALSE FALSE FALSE FALSE
```
