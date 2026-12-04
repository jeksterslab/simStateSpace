# Print Method for an Object of Class `ssmmodel`

Prints the model, the states, and the state space parameters of a
translator's result (for example
[`RICLPM2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/RICLPM2SSM.md)).

## Usage

``` r
# S3 method for class 'ssmmodel'
print(x, digits = 4, ...)
```

## Arguments

- x:

  Object of class `ssmmodel`.

- digits:

  Integer indicating the number of decimal places to display.

- ...:

  further arguments.

## Value

Returns `x` invisibly.

## See also

Other Model Translator Functions:
[`CLPM2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/CLPM2SSM.md),
[`CTPanel2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/CTPanel2SSM.md),
[`GCLM2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/GCLM2SSM.md),
[`LCMSR2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/LCMSR2SSM.md),
[`LCS2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/LCS2SSM.md),
[`RICLPM2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/RICLPM2SSM.md),
[`STARTS2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/STARTS2SSM.md),
[`SimSSMLCMSR()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMLCMSR.md),
[`SimSSMLCS()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMLCS.md),
[`SimSSMRICLPM()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMRICLPM.md)

## Examples

``` r
ssm <- STARTS2SSM(
  mu = 3,
  sigma_trait_l = sqrt(0.5),
  beta = 0.6,
  psi_l = sqrt(0.32),
  theta_l = sqrt(0.3)
)
print(ssm)
#> 
#> State space form of the model: starts 
#> 
#> States: trait_1, ar_1 
#> Dynamic states: ar_1 
#> 
#> mu0
#> trait_1    ar_1 
#>       3       0 
#> 
#> sigma0_l
#>         trait_1   ar_1
#> trait_1  0.7071 0.0000
#> ar_1     0.0000 0.7071
#> 
#> alpha
#> trait_1    ar_1 
#>       0       0 
#> 
#> beta
#>         trait_1 ar_1
#> trait_1       1  0.0
#> ar_1          0  0.6
#> 
#> psi_l
#>         trait_1   ar_1
#> trait_1       0 0.0000
#> ar_1          0 0.5657
#> 
#> nu
#> y_1 
#>   0 
#> 
#> lambda
#>     trait_1 ar_1
#> y_1       1    1
#> 
#> theta_l
#>        y_1
#> y_1 0.5477
```
