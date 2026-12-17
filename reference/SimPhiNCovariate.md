# Simulate Random Drift Matrices with a Covariate from the Multivariate Normal Distribution

This function simulates random drift matrices from the multivariate
normal distribution, allowing the mean drift matrix to vary as a linear
function of a covariate The function ensures that the generated drift
matrices are stable using
[`TestPhi()`](https://jeksterslab.github.io/simStateSpace/reference/TestPhi.md).

## Usage

``` r
SimPhiNCovariate(
  n,
  phi0,
  vcov_phi_vec_l,
  phi1,
  x,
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

- phi0:

  Numeric matrix. Baseline drift matrix (\\(\boldsymbol{\Phi}\_0\\)).

- vcov_phi_vec_l:

  Numeric matrix. Cholesky factorization (`t(chol(vcov_phi_vec))`) of
  the sampling variance-covariance matrix of \\(\operatorname{vec}
  \left( \boldsymbol{\Phi} \right)\\).

- phi1:

  Numeric matrix. Matrix of covariate effects mapping
  \\(\boldsymbol{x}\\) to \\(\operatorname{vec}(\boldsymbol{\Phi})\\).

- x:

  List of numeric vectors. Covariate values.

- margin:

  Numeric scalar specifying the stability threshold for the real part of
  the eigenvalues. The default `0.0` corresponds to the imaginary axis;
  values less than `0.0` enforce a stricter stability margin.

- auto_ubound:

  Numeric scalar specifying the upper bound for the diagonal elements of
  \\(\boldsymbol{\Phi}\\). Default is `0.0`, requiring all diagonal
  values to be \\(\leq 0\\).

- phi_lbound:

  Optional numeric matrix of same dim as `phi0`. Use NA for no lower
  bound.

- phi_ubound:

  Optional numeric matrix of same dim as `phi0`. Use NA for no upper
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
[`SimPhiN()`](https://jeksterslab.github.io/simStateSpace/reference/SimPhiN.md),
[`SimPhiN2()`](https://jeksterslab.github.io/simStateSpace/reference/SimPhiN2.md),
[`SimSSMLinSDEFixed()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMLinSDEFixed.md),
[`SimSSMLinSDEIVary()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMLinSDEIVary.md)

## Author

Ivan Jacob Agaloos Pesigan

## Examples

``` r
n <- 5
phi0 <- matrix(
  data = c(
    -0.357, 0.771, -0.450,
    0.0, -0.511, 0.729,
    0, 0, -0.693
  ),
  nrow = 3
)
vcov_phi_vec_l <- t(chol(0.001 * diag(9)))
# One scalar covariate per replication -------------------------------------
phi1 <- matrix(data = 0, nrow = 9, ncol = 1)
phi1[1, 1] <- 0.10 # x shifts phi[1,1]
x <- list(c(0), c(1), c(-1), c(0.5), c(2))
SimPhiNCovariate(
  n = n,
  phi0 = phi0,
  vcov_phi_vec_l = vcov_phi_vec_l,
  phi1 = phi1,
  x = x
)
#> [[1]]
#>            [,1]       [,2]        [,3]
#> [1,] -0.3688873  0.0589331 -0.07366026
#> [2,]  0.7511688 -0.5447515  0.01656109
#> [3,] -0.4276749  0.7476505 -0.70238889
#> 
#> [[2]]
#>            [,1]       [,2]         [,3]
#> [1,] -0.2259485 -0.0205724 -0.012855094
#> [2,]  0.7897942 -0.4964212 -0.006575651
#> [3,] -0.5031718  0.7506779 -0.703635971
#> 
#> [[3]]
#>            [,1]        [,2]         [,3]
#> [1,] -0.4545511 -0.03114368  0.004204148
#> [2,]  0.7417487 -0.51432810  0.002830728
#> [3,] -0.4567051  0.78037298 -0.751041900
#> 
#> [[4]]
#>            [,1]        [,2]        [,3]
#> [1,] -0.2736428  0.01803467 -0.02747529
#> [2,]  0.8130619 -0.47376900  0.01284700
#> [3,] -0.4681110  0.75099424 -0.72892738
#> 
#> [[5]]
#>            [,1]        [,2]         [,3]
#> [1,] -0.1461333  0.07636032  0.005591105
#> [2,]  0.7375980 -0.50032920 -0.051461230
#> [3,] -0.4113481  0.76416672 -0.707985661
#> 
#> attr(,"draws")
#> [1] 1 1 1 1 1
```
