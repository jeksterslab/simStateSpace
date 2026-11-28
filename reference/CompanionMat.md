# Create a Block Companion Matrix

Creates a block companion matrix from a list of coefficient matrices.

## Usage

``` r
CompanionMat(x)
```

## Arguments

- x:

  A list of numeric coefficient matrices.

## Value

A block companion matrix.

## Details

Let `x` be a list of coefficient matrices \\( \boldsymbol{\beta}\_{1},
\boldsymbol{\beta}\_{2}, \ldots, \boldsymbol{\beta}\_{p} \\), where each
\\(\boldsymbol{\beta}\_{j}\\) is a \\(q \times q\\) matrix. This
function returns the \\(pq \times pq\\) block companion matrix \$\$
\left( \begin{array}{ccccc} \boldsymbol{\beta}\_{1} &
\boldsymbol{\beta}\_{2} & \cdots & \boldsymbol{\beta}\_{p - 1} &
\boldsymbol{\beta}\_{p} \\\\ \boldsymbol{I} & \boldsymbol{0} & \cdots &
\boldsymbol{0} & \boldsymbol{0} \\\\ \boldsymbol{0} & \boldsymbol{I} &
\cdots & \boldsymbol{0} & \boldsymbol{0} \\\\ \vdots & \vdots & \ddots &
\vdots & \vdots \\\\ \boldsymbol{0} & \boldsymbol{0} & \cdots &
\boldsymbol{I} & \boldsymbol{0} \\\\ \end{array} \right) \$\$ whose
first block row holds the coefficient matrices and whose block
subdiagonal holds \\(q \times q\\) identity matrices, so that a
VAR(\\(p\\)) model can be written as a VAR(1) model of the stacked state
vector.

## References

Chow, S.-M., Ho, M. R., Hamaker, E. L., & Dolan, C. V. (2010).
Equivalence and differences between structural equation modeling and
state-space modeling techniques. *Structural Equation Modeling: A
Multidisciplinary Journal*, 17(2), 303-332.
[doi:10.1080/10705511003661553](https://doi.org/10.1080/10705511003661553)

Shumway, R. H., & Stoffer, D. S. (2017). *Time series analysis and its
applications: With R examples* (4th ed.). Springer International
Publishing.
[doi:10.1007/978-3-319-52452-8](https://doi.org/10.1007/978-3-319-52452-8)

## See also

Other Vector Autoregressive Model Functions:
[`SimSSMVARFixed()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMVARFixed.md),
[`SimSSMVARIVary()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMVARIVary.md)

## Author

Ivan Jacob Agaloos Pesigan

## Examples

``` r
beta <- list(
  matrix(
    data = c(
      0.40, 0.10,
      0.20, 0.30
    ),
    nrow = 2,
    ncol = 2
  ),
  matrix(
    data = c(
      0.10, 0.00,
      0.05, 0.10
    ),
    nrow = 2,
    ncol = 2
  )
)

CompanionMat(x = beta)
#>      [,1] [,2] [,3] [,4]
#> [1,]  0.4  0.2  0.1 0.05
#> [2,]  0.1  0.3  0.0 0.10
#> [3,]  1.0  0.0  0.0 0.00
#> [4,]  0.0  1.0  0.0 0.00
```
