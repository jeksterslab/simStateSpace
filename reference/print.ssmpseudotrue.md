# Print Method for an Object of Class `ssmpseudotrue`

Print Method for an Object of Class `ssmpseudotrue`

## Usage

``` r
# S3 method for class 'ssmpseudotrue'
print(x, digits = 4, ...)
```

## Arguments

- x:

  Object of class `ssmpseudotrue`
  ([`SSMPseudoTrue()`](https://jeksterslab.github.io/simStateSpace/reference/SSMPseudoTrue.md)).

- digits:

  Integer indicating the number of decimal places to display.

- ...:

  further arguments.

## Value

Returns `x` invisibly.

## See also

Other Population Value Functions:
[`SSMMomentsWide()`](https://jeksterslab.github.io/simStateSpace/reference/SSMMomentsWide.md),
[`SSMPseudoTrue()`](https://jeksterslab.github.io/simStateSpace/reference/SSMPseudoTrue.md),
[`SSMPulse()`](https://jeksterslab.github.io/simStateSpace/reference/SSMPulse.md)

## Examples

``` r
x <- STARTS2SSM(
  mu = 0,
  sigma_trait_l = sqrt(0.5),
  beta = 0.6,
  psi_l = sqrt(0.32),
  theta_l = sqrt(0.3)
)
fit <- CLPM2SSM(mu = 0.1, beta = 0.5, psi_l = 1)
print(SSMPseudoTrue(x = x, fit = fit, time = 4))
#> 
#> Pseudo-true values of the model: clpm 
#> 
#> Discrepancy: 0.1286  Free parameters: 4  df: 10  RMSEA: 0.1134  Converged: FALSE 
#> 
#> Pulse responses (generating `tau`, fitted `theta_star`):
#>  lag from to   tau theta_star mismatch
#>    1   y1 y1 0.600     0.6154   0.0154
#>    2   y1 y1 0.360     0.3787   0.0187
#>    3   y1 y1 0.216     0.2330   0.0170
#> 
#> State space form of the model: clpm 
#> 
#> States: process_1 
#> Dynamic states: process_1 
#> 
#> mu0
#> process_1 
#>         0 
#> 
#> sigma0_l
#>           process_1
#> process_1    1.1402
#> 
#> alpha
#> process_1 
#>         0 
#> 
#> beta
#>           process_1
#> process_1    0.6154
#> 
#> psi_l
#>           process_1
#> process_1    0.8987
#> 
#> nu
#> y_1 
#>   0 
#> 
#> lambda
#>     process_1
#> y_1         1
#> 
#> theta_l
#>     y_1
#> y_1   0
```
