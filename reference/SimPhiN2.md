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
#>            [,1]        [,2]        [,3]
#> [1,] -0.3665841  0.02817124 -0.04129504
#> [2,]  0.8230607 -0.47481374  0.02190297
#> [3,] -0.4706833  0.69994606 -0.65171267
#> 
#> [[2]]
#>            [,1]        [,2]         [,3]
#> [1,] -0.3673816 -0.03806897 -0.004031504
#> [2,]  0.7442987 -0.50976025  0.024625191
#> [3,] -0.4631249  0.68858103 -0.639463784
#> 
#> [[3]]
#>            [,1]         [,2]        [,3]
#> [1,] -0.3360939 -0.001098926 -0.03305881
#> [2,]  0.7107980 -0.567996635 -0.02084843
#> [3,] -0.4270504  0.688958595 -0.73002621
#> 
#> [[4]]
#>            [,1]         [,2]         [,3]
#> [1,] -0.3597767  0.007607618  0.008701521
#> [2,]  0.7699960 -0.516304065 -0.058718322
#> [3,] -0.4250745  0.785090401 -0.683662434
#> 
#> [[5]]
#>            [,1]        [,2]        [,3]
#> [1,] -0.3716244  0.01208888  0.01873928
#> [2,]  0.7309890 -0.48989799 -0.05202310
#> [3,] -0.4382249  0.71646607 -0.71361722
#> 
#> [[6]]
#>            [,1]        [,2]        [,3]
#> [1,] -0.4041651  0.04071929 -0.01808045
#> [2,]  0.8049719 -0.48818039  0.01817745
#> [3,] -0.3904628  0.72950318 -0.75544923
#> 
#> [[7]]
#>            [,1]        [,2]         [,3]
#> [1,] -0.3965349  0.01230369  0.024537618
#> [2,]  0.7289765 -0.51438771  0.004424916
#> [3,] -0.4089459  0.74821837 -0.671591371
#> 
#> [[8]]
#>            [,1]        [,2]        [,3]
#> [1,] -0.3857985 -0.02790938 -0.02713357
#> [2,]  0.7565946 -0.51450870 -0.01315138
#> [3,] -0.4434794  0.73741845 -0.70585406
#> 
#> [[9]]
#>            [,1]        [,2]         [,3]
#> [1,] -0.3513430  0.04739559  0.008537934
#> [2,]  0.7771177 -0.50543436  0.032753495
#> [3,] -0.4198681  0.73458864 -0.686157734
#> 
#> [[10]]
#>            [,1]        [,2]        [,3]
#> [1,] -0.3906311  0.02079933 -0.02104302
#> [2,]  0.7844661 -0.50564679  0.02132734
#> [3,] -0.4351141  0.68231535 -0.69674305
#> 
#> attr(,"projected")
#>  [1] FALSE FALSE FALSE FALSE FALSE FALSE FALSE FALSE FALSE FALSE
```
