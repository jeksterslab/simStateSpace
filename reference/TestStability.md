# Test Stability

Tests whether a matrix is stable, that is, whether the real parts of all
its eigenvalues are negative.

## Usage

``` r
TestStability(x, margin = 0)
```

## Arguments

- x:

  Numeric matrix.

- margin:

  Numeric scalar specifying the stability threshold for the real part of
  the eigenvalues. The default `0.0` corresponds to the imaginary axis;
  values less than `0.0` enforce a stricter stability margin.

## Value

Returns a logical scalar.

## Details

The function returns `TRUE` when \$\$ \max\_{j} \mathrm{Re} \left(
\lambda\_{j} \right) \< m \$\$ where \\(\lambda\_{j}\\) are the
eigenvalues of `x` and \\(m\\) is `margin`. For a drift matrix
\\(\boldsymbol{\Phi}\\), a stable matrix gives a stable continuous-time
process.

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

Other Test Functions:
[`TestPhi()`](https://jeksterslab.github.io/simStateSpace/reference/TestPhi.md),
[`TestPhiHurwitz()`](https://jeksterslab.github.io/simStateSpace/reference/TestPhiHurwitz.md),
[`TestStationarity()`](https://jeksterslab.github.io/simStateSpace/reference/TestStationarity.md)

## Author

Ivan Jacob Agaloos Pesigan

## Examples

``` r
x <- matrix(
  data = c(
    -0.357, 0.771, -0.450,
    0.0, -0.511, 0.729,
    0, 0, -0.693
  ),
  nrow = 3
)
TestStability(x)
#> [1] TRUE
```
