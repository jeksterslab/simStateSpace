# Test Stationarity

Tests whether a matrix is stationary, that is, whether the moduli of all
its eigenvalues are less than one.

## Usage

``` r
TestStationarity(x, margin = 1)
```

## Arguments

- x:

  Numeric matrix.

- margin:

  Numeric scalar specifying the stationarity threshold. Values less than
  1 indicate stricter stationarity criteria.

## Value

Returns a logical scalar.

## Details

The function returns `TRUE` when \$\$ \max\_{j} \left\| \lambda\_{j}
\right\| \< m \$\$ where \\(\lambda\_{j}\\) are the eigenvalues of `x`
and \\(m\\) is `margin`. For a transition matrix
\\(\boldsymbol{\beta}\\), a stationary matrix gives a stationary
discrete-time process.

## References

Chow, S.-M., Ho, M. R., Hamaker, E. L., & Dolan, C. V. (2010).
Equivalence and differences between structural equation modeling and
state-space modeling techniques. *Structural Equation Modeling: A
Multidisciplinary Journal*, 17(2), 303-332.
[doi:10.1080/10705511003661553](https://doi.org/10.1080/10705511003661553)

## See also

Other Test Functions:
[`TestPhi()`](https://jeksterslab.github.io/simStateSpace/reference/TestPhi.md),
[`TestPhiHurwitz()`](https://jeksterslab.github.io/simStateSpace/reference/TestPhiHurwitz.md),
[`TestStability()`](https://jeksterslab.github.io/simStateSpace/reference/TestStability.md)

## Author

Ivan Jacob Agaloos Pesigan

## Examples

``` r
x <- matrix(
  data = c(0.5, 0.3, 0.2, 0.4),
  nrow = 2
)
TestStationarity(x)
#> [1] TRUE

x <- matrix(
  data = c(0.9, -0.5, 0.8, 0.7),
  nrow = 2
)
TestStationarity(x)
#> [1] FALSE
```
