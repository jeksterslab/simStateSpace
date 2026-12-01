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
#> [1,] -0.3332594  0.01151611  0.02732402
#> [2,]  0.7744757 -0.50416234  0.01747841
#> [3,] -0.4717595  0.76799392 -0.72641719
#> 
#> [[2]]
#>            [,1]        [,2]         [,3]
#> [1,] -0.3651678  0.01186459  0.028521298
#> [2,]  0.7696397 -0.49402874 -0.002644659
#> [3,] -0.4923571  0.72538816 -0.681725925
#> 
#> [[3]]
#>            [,1]         [,2]         [,3]
#> [1,] -0.3457113 -0.005699674  0.009948973
#> [2,]  0.7771818 -0.500465951  0.004215175
#> [3,] -0.4642796  0.729717733 -0.661619634
#> 
#> [[4]]
#>            [,1]        [,2]        [,3]
#> [1,] -0.3510780  0.01999156 -0.01945107
#> [2,]  0.7566609 -0.54446160 -0.03594463
#> [3,] -0.4702529  0.69281320 -0.67138457
#> 
#> [[5]]
#>            [,1]        [,2]        [,3]
#> [1,] -0.3867675  0.03172234 -0.04857184
#> [2,]  0.8171194 -0.52969211 -0.02676881
#> [3,] -0.4178789  0.72707448 -0.67653943
#> 
#> [[6]]
#>            [,1]        [,2]        [,3]
#> [1,] -0.3513339 -0.01266371  0.03708117
#> [2,]  0.7391649 -0.51377015 -0.01282631
#> [3,] -0.4271746  0.69494614 -0.65187110
#> 
#> [[7]]
#>            [,1]        [,2]        [,3]
#> [1,] -0.3258546 -0.08316618 -0.03772009
#> [2,]  0.7821231 -0.53165309  0.01772518
#> [3,] -0.4379338  0.74403948 -0.67405916
#> 
#> [[8]]
#>            [,1]         [,2]        [,3]
#> [1,] -0.3809867  0.003325322 -0.01185042
#> [2,]  0.7686177 -0.460743316  0.03645802
#> [3,] -0.4270390  0.760359285 -0.69999583
#> 
#> [[9]]
#>            [,1]         [,2]        [,3]
#> [1,] -0.3677940 -0.008406826 -0.02012463
#> [2,]  0.7762543 -0.498595338 -0.06062717
#> [3,] -0.4695659  0.735575310 -0.71355396
#> 
#> [[10]]
#>            [,1]         [,2]        [,3]
#> [1,] -0.3611904 -0.003440691  0.03052988
#> [2,]  0.7453160 -0.492357511  0.02950243
#> [3,] -0.4586376  0.660977031 -0.67988174
#> 
#> attr(,"draws")
#>  [1] 1 1 1 1 1 1 1 1 1 1
```
