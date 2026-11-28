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

Returns a list of random drift matrices.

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
#> [1,] -0.3617891 -0.01156665 -0.04753395
#> [2,]  0.7871360 -0.50014870  0.03229100
#> [3,] -0.4319029  0.70291418 -0.70733089
#> 
#> [[2]]
#>            [,1]        [,2]         [,3]
#> [1,] -0.3443779  0.04254781  0.001425817
#> [2,]  0.8040584 -0.51556917 -0.036680008
#> [3,] -0.4969834  0.68981961 -0.679507768
#> 
#> [[3]]
#>            [,1]        [,2]        [,3]
#> [1,] -0.3564495 -0.01791724 -0.04563322
#> [2,]  0.7435663 -0.48446806 -0.01838064
#> [3,] -0.4498825  0.71147641 -0.68837754
#> 
#> [[4]]
#>            [,1]        [,2]         [,3]
#> [1,] -0.4037849 -0.00914248  0.000717545
#> [2,]  0.8082703 -0.55158870 -0.052726506
#> [3,] -0.4416296  0.75071973 -0.716328379
#> 
#> [[5]]
#>            [,1]        [,2]        [,3]
#> [1,] -0.4423024 -0.04010949 -0.02691601
#> [2,]  0.7662958 -0.49866270  0.02023395
#> [3,] -0.4735128  0.72523368 -0.71194584
#> 
#> [[6]]
#>            [,1]         [,2]         [,3]
#> [1,] -0.3265050  0.009618024 -0.055566704
#> [2,]  0.7573961 -0.502829356 -0.002825644
#> [3,] -0.4446522  0.727394818 -0.693840568
#> 
#> [[7]]
#>            [,1]        [,2]        [,3]
#> [1,] -0.4085185  0.02214202  0.05084673
#> [2,]  0.7820353 -0.51800588  0.01491232
#> [3,] -0.4928226  0.74517396 -0.65941060
#> 
#> [[8]]
#>            [,1]        [,2]         [,3]
#> [1,] -0.3738201  0.00872152  0.004343947
#> [2,]  0.7684964 -0.50388937  0.008644179
#> [3,] -0.4088417  0.75964389 -0.710705326
#> 
#> [[9]]
#>            [,1]        [,2]        [,3]
#> [1,] -0.3147556 -0.01028448 -0.02497204
#> [2,]  0.7891842 -0.49055472  0.02514259
#> [3,] -0.4856109  0.75181127 -0.70718519
#> 
#> [[10]]
#>            [,1]        [,2]        [,3]
#> [1,] -0.3225389 -0.02036617  0.05677797
#> [2,]  0.6914825 -0.55553803  0.01008559
#> [3,] -0.4412210  0.72539987 -0.67121153
#> 
```
