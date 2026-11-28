# Test Hurwitz Stability of a Drift Matrix

Tests whether a drift matrix is Hurwitz stable.

## Usage

``` r
TestPhiHurwitz(phi, eps = 0)
```

## Arguments

- phi:

  Numeric matrix. The drift matrix (\\(\boldsymbol{\Phi}\\)).

- eps:

  Nonnegative numeric tolerance (default `0.0`). The test checks that
  all eigenvalues have real parts below `-eps`.

## Value

Returns a logical scalar.

## Details

The function returns `TRUE` when \$\$ \max\_{j} \mathrm{Re} \left(
\lambda\_{j} \right) \< - \epsilon \$\$ where \\(\lambda\_{j}\\) are the
eigenvalues of the drift matrix \\(\boldsymbol{\Phi}\\) and
\\(\epsilon\\) is `eps`. Setting `eps = 0` gives the usual strict
condition. A small positive `eps` (for example, `1e-12`) guards against
floating-point round-off.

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
[`TestStability()`](https://jeksterslab.github.io/simStateSpace/reference/TestStability.md),
[`TestStationarity()`](https://jeksterslab.github.io/simStateSpace/reference/TestStationarity.md)

## Author

Ivan Jacob Agaloos Pesigan

## Examples

``` r
# Unstable example (spectral abscissa >= 0) --------------------------------
phi <- matrix(
  data = c(
    0.10, -0.40,
    0.50, 0.20
  ),
  nrow = 2
)
TestPhiHurwitz(phi = phi) # FALSE
#> [1] FALSE

# Stable example (all real parts < 0) --------------------------------------
phi <- matrix(
  data = c(
    -0.50, -0.20,
     1.00, -0.30
  ),
  nrow = 2
)
TestPhiHurwitz(phi = phi) # TRUE
#> [1] TRUE
TestPhiHurwitz(phi = phi, eps = 1e-12) # also TRUE with tolerance
#> [1] TRUE
```
