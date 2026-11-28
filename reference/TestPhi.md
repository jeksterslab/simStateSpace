# Test the Drift Matrix

Tests whether a drift matrix is stable and has nonpositive diagonal
elements.

## Usage

``` r
TestPhi(phi, margin = 0, auto_ubound = 0)
```

## Arguments

- phi:

  Numeric matrix. The drift matrix (\\(\boldsymbol{\Phi}\\)).

- margin:

  Numeric scalar specifying the stability threshold for the real part of
  the eigenvalues. The default `0.0` corresponds to the imaginary axis;
  values less than `0.0` enforce a stricter stability margin.

- auto_ubound:

  Numeric scalar specifying the upper bound for the diagonal elements of
  \\(\boldsymbol{\Phi}\\). Default is `0.0`, requiring all diagonal
  values to be \\(\leq 0\\).

## Value

Returns a logical scalar.

## Details

The function returns `TRUE` when both conditions hold: \$\$ \max\_{j}
\mathrm{Re} \left( \lambda\_{j} \right) \< m \quad \mathrm{and} \quad
\phi\_{jj} \leq u \quad \mathrm{for \\ all} \\ j \$\$ where
\\(\lambda\_{j}\\) are the eigenvalues and \\(\phi\_{jj}\\) the diagonal
elements of the drift matrix \\(\boldsymbol{\Phi}\\), \\(m\\) is
`margin`, and \\(u\\) is `auto_ubound`.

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
[`TestPhiHurwitz()`](https://jeksterslab.github.io/simStateSpace/reference/TestPhiHurwitz.md),
[`TestStability()`](https://jeksterslab.github.io/simStateSpace/reference/TestStability.md),
[`TestStationarity()`](https://jeksterslab.github.io/simStateSpace/reference/TestStationarity.md)

## Author

Ivan Jacob Agaloos Pesigan

## Examples

``` r
phi <- matrix(
  data = c(
    -0.357, 0.771, -0.450,
    0.0, -0.511, 0.729,
    0, 0, -0.693
  ),
  nrow = 3
)
TestPhi(phi = phi)
#> [1] TRUE
```
