# lavaan Syntax for a Panel Model

This function writes the `lavaan` model syntax that fits a panel model
to wide-format data. The model is the result of a translator such as
[`RICLPM2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/RICLPM2SSM.md),
whose parameter values are the starting values.

## Usage

``` r
SSM2Lavaan(x, time, first = 0, psi_equal = TRUE)
```

## Arguments

- x:

  Result of a translator:
  [`CLPM2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/CLPM2SSM.md),
  [`RICLPM2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/RICLPM2SSM.md),
  [`STARTS2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/STARTS2SSM.md),
  [`LCS2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/LCS2SSM.md),
  [`LCMSR2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/LCMSR2SSM.md),
  or
  [`GCLM2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/GCLM2SSM.md).

- time:

  Positive integer. Number of occasions (at least 2).

- first:

  Nonnegative integer. Number of the first occasion in the variable
  names. The default, `0`, gives `y1_0`, `y1_1`, and so on, the names in
  `as.data.frame(sim, long = FALSE)`; `1` gives the names in
  [`SSMMomentsWide()`](https://jeksterslab.github.io/simStateSpace/reference/SSMMomentsWide.md).

- psi_equal:

  Logical. If `TRUE` (default), the process noise covariance matrix is
  the same on every occasion, as in the state space model. If `FALSE`,
  it is free on every occasion.

## Value

Returns a character string. Print it with
[`cat()`](https://rdrr.io/r/base/cat.html).

## Details

Fit the syntax with
[`lavaan::lavaan()`](https://rdrr.io/pkg/lavaan/man/lavaan.html), which
adds no parameters to those written. Labels are the names of the
translator's arguments with the row and column (for example, `beta_2_1`
is the effect of variable 1 on variable 2). Covariance matrices are
labeled without the `_l` of their Cholesky factors (for example,
`psi_2_1` is an element of `psi`, not of `psi_l`). A label used on
several occasions is one parameter.

The free parameters come from the model: means, lagged effects, and
covariance matrices are free even where the starting value is zero.
(This differs from
[`SSMPseudoTrue()`](https://jeksterslab.github.io/simStateSpace/reference/SSMPseudoTrue.md),
where a zero starting value fixes the parameter.) A zero variance is
fixed at zero, with its covariances, and so is a zero covariance of the
measurement errors. For example, the RI-CLPM has no measurement error
unless `theta_l` is given. The covariance matrix of the dynamic states
at the first occasion is free (`sigma0_dyn`); it is not constrained to
the stationary covariance matrix. In the general cross-lagged model, the
first shock has the covariance matrix `psi`, and `sigma0_pred` is the
covariance matrix of the rest of the within-person components at the
first occasion.

With `psi_equal = FALSE`, the process noise covariance matrix differs
across occasions, and the occasion is added to its labels (for example,
`psi_2_1_t3`).

The continuous-time panel model
([`CTPanel2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/CTPanel2SSM.md))
has no `lavaan` form with its own parameters; use
[`SSM2OpenMx()`](https://jeksterslab.github.io/simStateSpace/reference/SSM2OpenMx.md)
or
[`SSM2Dynr()`](https://jeksterslab.github.io/simStateSpace/reference/SSM2Dynr.md).

## References

Rosseel, Y. (2012). lavaan: An R package for structural equation
modeling. *Journal of Statistical Software*, *48*(2), 1–36.
[doi:10.18637/jss.v048.i02](https://doi.org/10.18637/jss.v048.i02)

## See also

Other Model Fitting Syntax Functions:
[`SSM2Dynr()`](https://jeksterslab.github.io/simStateSpace/reference/SSM2Dynr.md),
[`SSM2OpenMx()`](https://jeksterslab.github.io/simStateSpace/reference/SSM2OpenMx.md)

## Author

Ivan Jacob Agaloos Pesigan

## Examples

``` r
ssm <- RICLPM2SSM(
  mu = c(3, 2),
  sigma_trait_l = t(chol(matrix(data = c(1, 0.5, 0.5, 1), nrow = 2))),
  beta = matrix(data = c(0.50, 0.15, 0.10, 0.40), nrow = 2),
  psi_l = t(chol(matrix(data = c(0.5, 0.1, 0.1, 0.5), nrow = 2)))
)
model <- SSM2Lavaan(x = ssm, time = 4)
cat(model)
#> # traits
#> trait_1 =~ 1 * y1_0 + 1 * y1_1 + 1 * y1_2 + 1 * y1_3
#> trait_2 =~ 1 * y2_0 + 1 * y2_1 + 1 * y2_2 + 1 * y2_3
#> # dynamic states
#> within_1_0 =~ 1 * y1_0
#> within_2_0 =~ 1 * y2_0
#> within_1_1 =~ 1 * y1_1
#> within_2_1 =~ 1 * y2_1
#> within_1_2 =~ 1 * y1_2
#> within_2_2 =~ 1 * y2_2
#> within_1_3 =~ 1 * y1_3
#> within_2_3 =~ 1 * y2_3
#> # lagged effects
#> within_1_1 ~
#>   beta_1_1 * within_1_0 + start(0.5) * within_1_0 +
#>   beta_1_2 * within_2_0 + start(0.1) * within_2_0
#> within_2_1 ~
#>   beta_2_1 * within_1_0 + start(0.15) * within_1_0 +
#>   beta_2_2 * within_2_0 + start(0.4) * within_2_0
#> within_1_2 ~
#>   beta_1_1 * within_1_1 + start(0.5) * within_1_1 +
#>   beta_1_2 * within_2_1 + start(0.1) * within_2_1
#> within_2_2 ~
#>   beta_2_1 * within_1_1 + start(0.15) * within_1_1 +
#>   beta_2_2 * within_2_1 + start(0.4) * within_2_1
#> within_1_3 ~
#>   beta_1_1 * within_1_2 + start(0.5) * within_1_2 +
#>   beta_1_2 * within_2_2 + start(0.1) * within_2_2
#> within_2_3 ~
#>   beta_2_1 * within_1_2 + start(0.15) * within_1_2 +
#>   beta_2_2 * within_2_2 + start(0.4) * within_2_2
#> # process noise
#> within_1_1 ~~ psi_1_1 * within_1_1 + start(0.5) * within_1_1
#> within_2_1 ~~ psi_2_1 * within_1_1 + start(0.1) * within_1_1
#> within_2_1 ~~ psi_2_2 * within_2_1 + start(0.5) * within_2_1
#> within_1_2 ~~ psi_1_1 * within_1_2 + start(0.5) * within_1_2
#> within_2_2 ~~ psi_2_1 * within_1_2 + start(0.1) * within_1_2
#> within_2_2 ~~ psi_2_2 * within_2_2 + start(0.5) * within_2_2
#> within_1_3 ~~ psi_1_1 * within_1_3 + start(0.5) * within_1_3
#> within_2_3 ~~ psi_2_1 * within_1_3 + start(0.1) * within_1_3
#> within_2_3 ~~ psi_2_2 * within_2_3 + start(0.5) * within_2_3
#> # first occasion
#> within_1_0 ~~ sigma0_dyn_1_1 * within_1_0 + start(0.705657) * within_1_0
#> within_2_0 ~~ sigma0_dyn_2_1 * within_1_0 + start(0.22776) * within_1_0
#> within_2_0 ~~ sigma0_dyn_2_2 * within_2_0 + start(0.646677) * within_2_0
#> # covariance matrix of the traits or growth factors
#> trait_1 ~~ sigma_trait_1_1 * trait_1 + start(1) * trait_1
#> trait_2 ~~ sigma_trait_2_1 * trait_1 + start(0.5) * trait_1
#> trait_2 ~~ sigma_trait_2_2 * trait_2 + start(1) * trait_2
#> # means
#> trait_1 ~ mu_1 * 1 + start(3) * 1
#> trait_2 ~ mu_2 * 1 + start(2) * 1
#> y1_0 ~ 0 * 1
#> y2_0 ~ 0 * 1
#> y1_1 ~ 0 * 1
#> y2_1 ~ 0 * 1
#> y1_2 ~ 0 * 1
#> y2_2 ~ 0 * 1
#> y1_3 ~ 0 * 1
#> y2_3 ~ 0 * 1
#> # measurement error
#> y1_0 ~~ 0 * y1_0
#> y2_0 ~~ 0 * y2_0
#> y1_1 ~~ 0 * y1_1
#> y2_1 ~~ 0 * y2_1
#> y1_2 ~~ 0 * y1_2
#> y2_2 ~~ 0 * y2_2
#> y1_3 ~~ 0 * y1_3
#> y2_3 ~~ 0 * y2_3
# fit <- lavaan::lavaan(
#   model = model,
#   data = as.data.frame(sim, long = FALSE)
# )
```
