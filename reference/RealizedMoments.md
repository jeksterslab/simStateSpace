# Realized Moments of Random Person-Specific Matrices

This function computes the moments of the matrices returned by
[`SimBetaN()`](https://jeksterslab.github.io/simStateSpace/reference/SimBetaN.md),
[`SimPhiN()`](https://jeksterslab.github.io/simStateSpace/reference/SimPhiN.md),
[`SimBetaNCovariate()`](https://jeksterslab.github.io/simStateSpace/reference/SimBetaNCovariate.md),
[`SimPhiNCovariate()`](https://jeksterslab.github.io/simStateSpace/reference/SimPhiNCovariate.md),
[`SimBetaN2()`](https://jeksterslab.github.io/simStateSpace/reference/SimBetaN2.md),
and
[`SimPhiN2()`](https://jeksterslab.github.io/simStateSpace/reference/SimPhiN2.md)
(or any list of matrices of the same dimensions). Screening for
stability (redrawing or projecting) changes the distribution of the
draws, so the realized moments can differ from the nominal values.

## Usage

``` r
RealizedMoments(x)
```

## Arguments

- x:

  List of numeric matrices of the same dimensions, for example, the
  output of
  [`SimBetaN()`](https://jeksterslab.github.io/simStateSpace/reference/SimBetaN.md).

## Value

Returns an object of class `realizedmoments`, a list with the following
elements:

- mean:

  Matrix of the means of the elements.

- vcov:

  Covariance matrix of the vectorized matrices.

- se_mean:

  Matrix of the Monte Carlo standard errors of the means.

- n:

  Number of matrices.

- draws:

  Total number of draws, or `NA` without the attribute `draws`.

- rejection_rate:

  Proportion of draws rejected, or `NA` without the attribute `draws`.

- projection_rate:

  Proportion of draws projected, or `NA` without the attribute
  `projected`.

## Details

For \\(n\\) matrices \\(\mathbf{X}\_{i}\\), the function returns the
mean \\( \bar{\mathbf{X}} = n^{-1} \sum\_{i = 1}^{n} \mathbf{X}\_{i}
\\), the sample covariance matrix of \\(\operatorname{vec} \left(
\mathbf{X}\_{i} \right)\\), and the Monte Carlo standard error of each
element of the mean (the square root of the variance divided by
\\(n\\)). When `x` has the attribute `draws` (from
[`SimBetaN()`](https://jeksterslab.github.io/simStateSpace/reference/SimBetaN.md),
[`SimPhiN()`](https://jeksterslab.github.io/simStateSpace/reference/SimPhiN.md),
[`SimBetaNCovariate()`](https://jeksterslab.github.io/simStateSpace/reference/SimBetaNCovariate.md),
or
[`SimPhiNCovariate()`](https://jeksterslab.github.io/simStateSpace/reference/SimPhiNCovariate.md)),
the rejection rate is \\(1 - n / D\\), where \\(D\\) is the total number
of draws. When `x` has the attribute `projected` (from
[`SimBetaN2()`](https://jeksterslab.github.io/simStateSpace/reference/SimBetaN2.md)
or
[`SimPhiN2()`](https://jeksterslab.github.io/simStateSpace/reference/SimPhiN2.md)),
the projection rate is the proportion of projected draws.

To report the realized truth of a simulation study, draw a large `n`
(for example, `1e5`) once, with the settings of the study, independent
of the replications.

## References

Chow, S.-M., Ho, M. R., Hamaker, E. L., & Dolan, C. V. (2010).
Equivalence and differences between structural equation modeling and
state-space modeling techniques. *Structural Equation Modeling: A
Multidisciplinary Journal*, 17(2), 303-332.
[doi:10.1080/10705511003661553](https://doi.org/10.1080/10705511003661553)

## See also

Other State Space Model Functions:
[`ProjectToStability()`](https://jeksterslab.github.io/simStateSpace/reference/ProjectToStability.md),
[`SSMCovEta()`](https://jeksterslab.github.io/simStateSpace/reference/SSMCovEta.md),
[`SSMCovY()`](https://jeksterslab.github.io/simStateSpace/reference/SSMCovY.md),
[`SSMInterceptEta()`](https://jeksterslab.github.io/simStateSpace/reference/SSMInterceptEta.md),
[`SSMInterceptY()`](https://jeksterslab.github.io/simStateSpace/reference/SSMInterceptY.md),
[`SSMMeanEta()`](https://jeksterslab.github.io/simStateSpace/reference/SSMMeanEta.md),
[`SSMMeanY()`](https://jeksterslab.github.io/simStateSpace/reference/SSMMeanY.md),
[`SimAlphaN()`](https://jeksterslab.github.io/simStateSpace/reference/SimAlphaN.md),
[`SimBetaN()`](https://jeksterslab.github.io/simStateSpace/reference/SimBetaN.md),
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
set.seed(42)
beta <- matrix(
  data = c(0.7, 0.0, 0.0, 0.6),
  nrow = 2
)
vcov_beta_vec_l <- t(chol(0.04 * diag(4)))
# redraw until stationary
x <- SimBetaN(
  n = 1000,
  beta = beta,
  vcov_beta_vec_l = vcov_beta_vec_l
)
RealizedMoments(x = x)
#> Realized moments of 1000 matrices
#> 
#> Mean:
#>        [,1]   [,2]
#> [1,] 0.6655 0.0130
#> [2,] 0.0011 0.5868
#> 
#> Monte Carlo standard error of the mean:
#>        [,1]   [,2]
#> [1,] 0.0055 0.0061
#> [2,] 0.0063 0.0058
#> 
#> Variances of the elements (column-major order):
#> [1] 0.0303 0.0401 0.0375 0.0339
#> 
#> Draws: 1121 
#> Rejection rate: 0.1079 
# project onto the stable set
x <- SimBetaN2(
  n = 1000,
  beta = beta,
  vcov_beta_vec_l = vcov_beta_vec_l
)
RealizedMoments(x = x)
#> Realized moments of 1000 matrices
#> 
#> Mean:
#>        [,1]   [,2]
#> [1,] 0.6818 0.0045
#> [2,] 0.0063 0.5929
#> 
#> Monte Carlo standard error of the mean:
#>        [,1]   [,2]
#> [1,] 0.0058 0.0062
#> [2,] 0.0063 0.0062
#> 
#> Variances of the elements (column-major order):
#> [1] 0.0339 0.0396 0.0389 0.0384
#> 
#> Projection rate: 0.142 
```
