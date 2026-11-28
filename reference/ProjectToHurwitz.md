# Project Matrix to Hurwitz Stability

Shifts a square matrix left on the real axis so that its spectral
abscissa (maximum real part of the eigenvalues) is strictly less than
`-margin`. This is useful for ensuring that continuous-time drift
matrices (e.g. in linear SDEs/state-space models) are Hurwitz-stable. If
the matrix already satisfies the margin, it is returned unchanged.

## Usage

``` r
ProjectToHurwitz(x, margin = 0.001)
```

## Arguments

- x:

  Numeric square matrix.

- margin:

  Positive numeric. Target buffer inside the Hurwitz region; the result
  satisfies \\(\max \Re\\{\lambda_i(x^\star)\\} \le -\text{margin}\\)
  (default `1e-3`).

## Value

A numeric matrix of the same dimensions as `x`, shifted if necessary to
satisfy the Hurwitz stability constraint.

## Details

The projection is performed by subtracting a multiple of the identity:
\$\$x^\star = x - (\alpha + \text{margin}) I,\$\$ where \\(\alpha = \max
\Re\\{\lambda_i(x)\\}\\) is the spectral abscissa.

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
[`SimPhiN()`](https://jeksterslab.github.io/simStateSpace/reference/SimPhiN.md),
[`SimPhiN2()`](https://jeksterslab.github.io/simStateSpace/reference/SimPhiN2.md),
[`SimPhiNCovariate()`](https://jeksterslab.github.io/simStateSpace/reference/SimPhiNCovariate.md),
[`SimSSMLinSDEFixed()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMLinSDEFixed.md),
[`SimSSMLinSDEIVary()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMLinSDEIVary.md)

## Author

Ivan Jacob Agaloos Pesigan

## Examples

``` r
# Unstable (spectral abscissa >= 0) ----------------------------------------
x <- matrix(
  data = c(
    0.10, -0.40,
    0.50, 0.20
  ),
  nrow = 2
)
SpectralAbscissa(x = x) # >= 0
#> [1] 0.15
SpectralAbscissa(x = ProjectToHurwitz(x = x)) # <= -1e-3 (default margin)
#> [1] -0.001

# Already Hurwitz-stable is returned unchanged up to numerics --------------
x <- matrix(
  data = c(
    -0.50, -0.20,
     1.00, -0.30
  ),
  nrow = 2
)
SpectralAbscissa(x = x) # < 0
#> [1] -0.4
identical(ProjectToHurwitz(x = x), x)
#> [1] TRUE
```
