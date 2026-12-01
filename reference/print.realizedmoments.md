# Print Method for an Object of Class `realizedmoments`

Print Method for an Object of Class `realizedmoments`

## Usage

``` r
# S3 method for class 'realizedmoments'
print(x, digits = 4, ...)
```

## Arguments

- x:

  Object of class `realizedmoments`, the output of
  [`RealizedMoments()`](https://jeksterslab.github.io/simStateSpace/reference/RealizedMoments.md).

- digits:

  Integer. Number of digits to print.

- ...:

  Additional arguments.

## Value

Prints the realized means, their Monte Carlo standard errors, and the
rejection or projection rate, and returns `x` invisibly.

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
x <- SimBetaN(
  n = 100,
  beta = beta,
  vcov_beta_vec_l = vcov_beta_vec_l
)
print(RealizedMoments(x = x))
#> Realized moments of 100 matrices
#> 
#> Mean:
#>         [,1]   [,2]
#> [1,]  0.6513 0.0288
#> [2,] -0.0650 0.5951
#> 
#> Monte Carlo standard error of the mean:
#>        [,1]   [,2]
#> [1,] 0.0155 0.0192
#> [2,] 0.0199 0.0195
#> 
#> Variances of the elements (column-major order):
#> [1] 0.0239 0.0397 0.0367 0.0379
#> 
#> Draws: 111 
#> Rejection rate: 0.0991 
```
