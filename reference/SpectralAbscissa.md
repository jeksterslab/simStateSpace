# Spectral Abscissa

Returns the maximum real part of the eigenvalues of a square matrix. For
continuous-time stability (Hurwitz), a matrix is stable if the spectral
abscissa is strictly less than 0.

## Usage

``` r
SpectralAbscissa(x)
```

## Arguments

- x:

  Numeric square matrix.

## Value

Numeric value \\(\alpha(x) = \max \Re(\lambda_i(x))\\).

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

## Author

Ivan Jacob Agaloos Pesigan

## Examples

``` r
# Hurwitz-stable (spectral abscissa < 0) -----------------------------------
x <- matrix(
  data = c(
    -0.5, -0.2,
     1.0, -0.3
  ),
  nrow = 2
)
SpectralAbscissa(x = x) # < 0
#> [1] -0.4

# Unstable (spectral abscissa > 0) -----------------------------------------
x <- matrix(
  data = c(
     0.10, 0.50,
    -0.40, 0.20
  ),
  nrow = 2
)
SpectralAbscissa(x = x) # > 0
#> [1] 0.15
```
