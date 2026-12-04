# Simulate Random Drift Matrices from the Multivariate Normal Distribution and Project to Hurwitz

This function simulates random dirft matrices from the multivariate
normal distribution then projects each draw to the Hurwitz-stable region
using
[`ProjectToHurwitz()`](https://jeksterslab.github.io/simStateSpace/reference/ProjectToHurwitz.md).

## Usage

``` r
SimPhiN2(n, phi, vcov_phi_vec_l, margin = 0.001)
```

## Arguments

- n:

  Positive integer. Number of replications.

- phi:

  Numeric matrix. The drift matrix (\\(\boldsymbol{\Phi}\\)).

- vcov_phi_vec_l:

  Numeric matrix. Cholesky factorization (`t(chol(vcov_phi_vec))`) of
  the sampling variance-covariance matrix of \\(\operatorname{vec}
  \left( \boldsymbol{\Phi} \right)\\).

- margin:

  Positive numeric. Target buffer so that the spectral abscissa is
  \\(\le -\text{margin}\\) (default `1e-3`).

## Value

Returns a list of random drift matrices. The attribute `projected` is a
logical vector of length `n`: `TRUE` where the projection changed the
draw. See
[`RealizedMoments()`](https://jeksterslab.github.io/simStateSpace/reference/RealizedMoments.md).

## References

Chow, S.-M., Ho, M. R., Hamaker, E. L., & Dolan, C. V. (2010).
Equivalence and differences between structural equation modeling and
state-space modeling techniques. *Structural Equation Modeling: A
Multidisciplinary Journal*, 17(2), 303-332.
[doi:10.1080/10705511003661553](https://doi.org/10.1080/10705511003661553)

Chow, S.-M., Losardo, D., Park, J., & Molenaar, P. C. M. (2023).
Continuous-time dynamic models: Connections to structural equation
models and other discrete-time models. In R. H. Hoyle (Ed.), Handbook of
structural equation modeling (2nd ed.). The Guilford Press.

Harvey, A. C. (1990). Forecasting, structural time series models and the
Kalman filter. Cambridge University Press.
[doi:10.1017/cbo9781107049994](https://doi.org/10.1017/cbo9781107049994)

## See also

Other Linear Stochastic Differential Equation Model Functions:
[`ExpMat()`](https://jeksterslab.github.io/simStateSpace/reference/ExpMat.md),
[`LinSDECovDeltaT()`](https://jeksterslab.github.io/simStateSpace/reference/LinSDECovDeltaT.md),
[`LinSDECovEta()`](https://jeksterslab.github.io/simStateSpace/reference/LinSDECovEta.md),
[`LinSDECovY()`](https://jeksterslab.github.io/simStateSpace/reference/LinSDECovY.md),
[`LinSDEInterceptEta()`](https://jeksterslab.github.io/simStateSpace/reference/LinSDEInterceptEta.md),
[`LinSDEInterceptY()`](https://jeksterslab.github.io/simStateSpace/reference/LinSDEInterceptY.md),
[`LinSDEMeanEta()`](https://jeksterslab.github.io/simStateSpace/reference/LinSDEMeanEta.md),
[`LinSDEMeanY()`](https://jeksterslab.github.io/simStateSpace/reference/LinSDEMeanY.md),
[`LogMat()`](https://jeksterslab.github.io/simStateSpace/reference/LogMat.md),
[`ProjectToHurwitz()`](https://jeksterslab.github.io/simStateSpace/reference/ProjectToHurwitz.md),
[`SimPhiN()`](https://jeksterslab.github.io/simStateSpace/reference/SimPhiN.md),
[`SimPhiNCovariate()`](https://jeksterslab.github.io/simStateSpace/reference/SimPhiNCovariate.md),
[`SimSSMLinSDEFixed()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMLinSDEFixed.md),
[`SimSSMLinSDEIVary()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMLinSDEIVary.md)

## Author

Ivan Jacob Agaloos Pesigan

## Examples

``` r
n <- 10
phi <- matrix(
  data = c(
    -0.357, 0.771, -0.450,
    0.0, -0.511, 0.729,
    0, 0, -0.693
  ),
  nrow = 3
)
vcov_phi_vec_l <- t(chol(0.001 * diag(9)))
SimPhiN2(n = n, phi = phi, vcov_phi_vec_l = vcov_phi_vec_l)
#> [[1]]
#>            [,1]        [,2]         [,3]
#> [1,] -0.3010031 -0.01636412  0.016285912
#> [2,]  0.7916652 -0.52456754  0.009698093
#> [3,] -0.4233871  0.71449010 -0.692647010
#> 
#> [[2]]
#>            [,1]        [,2]         [,3]
#> [1,] -0.3373647 -0.05315975 -0.002351806
#> [2,]  0.7994342 -0.50437792 -0.008306115
#> [3,] -0.4807968  0.72313725 -0.679978508
#> 
#> [[3]]
#>            [,1]        [,2]         [,3]
#> [1,] -0.3898371 -0.03293897  0.036047408
#> [2,]  0.7759054 -0.47255575  0.003203082
#> [3,] -0.4229429  0.71279193 -0.653853747
#> 
#> [[4]]
#>            [,1]        [,2]         [,3]
#> [1,] -0.3610598 -0.03070122 -0.012865572
#> [2,]  0.7759780 -0.49912050 -0.002097819
#> [3,] -0.4357332  0.73296891 -0.732031396
#> 
#> [[5]]
#>            [,1]        [,2]          [,3]
#> [1,] -0.3326498 -0.01167222  0.0147457548
#> [2,]  0.7754318 -0.49432398 -0.0002432602
#> [3,] -0.4808306  0.70447900 -0.6628494180
#> 
#> [[6]]
#>            [,1]        [,2]        [,3]
#> [1,] -0.3468844 -0.03112595  0.03085365
#> [2,]  0.7855310 -0.51244117 -0.02303317
#> [3,] -0.4240863  0.78046259 -0.73472245
#> 
#> [[7]]
#>            [,1]         [,2]         [,3]
#> [1,] -0.3890003 -0.004602643  0.009677946
#> [2,]  0.7996809 -0.500046962 -0.041549012
#> [3,] -0.4625594  0.721429325 -0.691633576
#> 
#> [[8]]
#>            [,1]        [,2]        [,3]
#> [1,] -0.3220277  0.01404942 -0.02803669
#> [2,]  0.7859805 -0.49822666 -0.02960668
#> [3,] -0.4235091  0.71273612 -0.71795901
#> 
#> [[9]]
#>            [,1]        [,2]         [,3]
#> [1,] -0.3358800  0.01408636 -0.005312271
#> [2,]  0.7849572 -0.53025587 -0.003476945
#> [3,] -0.4286989  0.74416102 -0.697226311
#> 
#> [[10]]
#>            [,1]        [,2]        [,3]
#> [1,] -0.3499966  0.02056951  0.01348144
#> [2,]  0.7701208 -0.48767885  0.03146623
#> [3,] -0.4394316  0.74536039 -0.72570300
#> 
#> attr(,"projected")
#>  [1] FALSE FALSE FALSE FALSE FALSE FALSE FALSE FALSE FALSE FALSE
```
