# Simulate Random Drift Matrices from the Multivariate Normal Distribution

This function simulates random drift matrices from the multivariate
normal distribution. The function ensures that the generated drift
matrices are stable using
[`TestPhi()`](https://jeksterslab.github.io/simStateSpace/reference/TestPhi.md).

## Usage

``` r
SimPhiN(
  n,
  phi,
  vcov_phi_vec_l,
  margin = 0,
  auto_ubound = 0,
  phi_lbound = NULL,
  phi_ubound = NULL,
  bound = FALSE,
  max_iter = 100000L
)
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

  Numeric scalar specifying the stability threshold for the real part of
  the eigenvalues. The default `0.0` corresponds to the imaginary axis;
  values less than `0.0` enforce a stricter stability margin.

- auto_ubound:

  Numeric scalar specifying the upper bound for the diagonal elements of
  \\(\boldsymbol{\Phi}\\). Default is `0.0`, requiring all diagonal
  values to be \\(\leq 0\\).

- phi_lbound:

  Optional numeric matrix of same dim as `phi`. Use NA for no lower
  bound.

- phi_ubound:

  Optional numeric matrix of same dim as `phi`. Use NA for no upper
  bound.

- bound:

  Logical; if TRUE, resample until all elements respect bounds (NA
  bounds ignored).

- max_iter:

  Safety cap on resampling attempts per draw.

## Value

Returns a list of random drift matrices. The attribute `draws` is an
integer vector of length `n`: the number of draws made for each accepted
matrix (1 means accepted on the first draw). See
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
[`SimPhiN2()`](https://jeksterslab.github.io/simStateSpace/reference/SimPhiN2.md),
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
SimPhiN(n = n, phi = phi, vcov_phi_vec_l = vcov_phi_vec_l)
#> [[1]]
#>            [,1]        [,2]        [,3]
#> [1,] -0.3547452 -0.02461918 -0.06478984
#> [2,]  0.7530892 -0.50751670  0.05509086
#> [3,] -0.4688655  0.70655968 -0.68446117
#> 
#> [[2]]
#>            [,1]       [,2]         [,3]
#> [1,] -0.3810105  0.0124981 -0.043330340
#> [2,]  0.7873345 -0.4826901  0.002634597
#> [3,] -0.4924732  0.7126965 -0.712985701
#> 
#> [[3]]
#>            [,1]        [,2]         [,3]
#> [1,] -0.3954912  0.05220034  0.105824601
#> [2,]  0.7517521 -0.50271546 -0.002776411
#> [3,] -0.4263377  0.69133974 -0.667235006
#> 
#> [[4]]
#>            [,1]         [,2]        [,3]
#> [1,] -0.3613540 -0.006635219  0.05256677
#> [2,]  0.7467754 -0.556992487  0.02507494
#> [3,] -0.4348143  0.673582230 -0.72273498
#> 
#> [[5]]
#>            [,1]        [,2]        [,3]
#> [1,] -0.3444381  0.01046443  0.03356583
#> [2,]  0.8192457 -0.51253439 -0.01478627
#> [3,] -0.4331196  0.71766281 -0.69580452
#> 
#> [[6]]
#>            [,1]       [,2]        [,3]
#> [1,] -0.3366088 -0.0224335  0.05942769
#> [2,]  0.8402236 -0.4653530  0.06744195
#> [3,] -0.4594818  0.8073419 -0.68891913
#> 
#> [[7]]
#>            [,1]        [,2]         [,3]
#> [1,] -0.3468444 -0.05814289  0.006976662
#> [2,]  0.8095561 -0.50697214  0.006127240
#> [3,] -0.4237145  0.72001802 -0.706640033
#> 
#> [[8]]
#>            [,1]        [,2]         [,3]
#> [1,] -0.3672206  0.05612741  0.013138110
#> [2,]  0.7197949 -0.47935652  0.006090897
#> [3,] -0.4267626  0.77996280 -0.711395976
#> 
#> [[9]]
#>            [,1]        [,2]        [,3]
#> [1,] -0.3355654  0.02119265 -0.01645978
#> [2,]  0.8083835 -0.47025571  0.04468344
#> [3,] -0.4346869  0.72512512 -0.65520432
#> 
#> [[10]]
#>            [,1]         [,2]        [,3]
#> [1,] -0.3487806 -0.000141092 -0.03150712
#> [2,]  0.7952908 -0.488335624  0.02961945
#> [3,] -0.4076872  0.756867675 -0.68758602
#> 
#> attr(,"draws")
#>  [1] 1 1 1 1 1 1 1 1 1 1
```
