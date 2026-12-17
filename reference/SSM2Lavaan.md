# lavaan Code for a State Space or Panel Model

This function writes the R code that fits a state space or panel model
to wide-format data with `lavaan`. The values in `x` are the starting
values.

## Usage

``` r
SSM2Lavaan(
  x,
  data = "data",
  fixed = "lambda",
  time,
  first = 0,
  psi_equal = TRUE
)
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
  [`GCLM2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/GCLM2SSM.md);
  or a list with the arguments of
  [`SimSSMFixed()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMFixed.md)
  (`mu0`, `sigma0_l`, `alpha`, `beta`, `psi_l`, `nu`, `lambda`,
  `theta_l`).

- data:

  Character string. Name of the data frame in the code. It cannot be a
  name that the code assigns, such as `"model"` or `"fit"`.

- fixed:

  Character vector. Used only when `x` is a list: names of the vectors
  and matrices to hold at their values (covariance matrices without
  `_l`, for example `"sigma0"`). The default holds the factor loadings
  (`"lambda"`).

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

The code needs a data frame in wide format with the columns `y1_0`,
`y2_0`, ..., `y1_1`, and so on, as `as.data.frame(long = FALSE)` returns
for simulated data (see `first`). It creates the model syntax (`model`)
and fits it (`fit`) with
[`lavaan::lavaan()`](https://rdrr.io/pkg/lavaan/man/lavaan.html), which
adds no parameters to those written, by full information maximum
likelihood (`missing = "ml"`), so that missing values are handled as in
[`SSM2OpenMx()`](https://jeksterslab.github.io/simStateSpace/reference/SSM2OpenMx.md)
and
[`SSM2Dynr()`](https://jeksterslab.github.io/simStateSpace/reference/SSM2Dynr.md).
Run it with `eval(parse(text = code))`, or write it to a file with
[`cat()`](https://rdrr.io/r/base/cat.html) and edit it. `lavaan` is not
needed to write the code.

With `psi_equal = FALSE`, the process noise covariance matrix differs
across occasions, and the occasion is added to its labels (for example,
`psi_2_1_t3`).

### Translators

Labels are the names of the translator's arguments with the row and
column (for example, `beta_2_1` is the effect of variable 1 on variable
2). Covariance matrices are labeled without the `_l` of their Cholesky
factors (for example, `psi_2_1` is an element of `psi`, not of `psi_l`).
A label used on several occasions is one parameter.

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

### Lists of state space parameters

For a list of the arguments of
[`SimSSMFixed()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMFixed.md),
the state space model is unrolled over `time` occasions: the states
`eta1_0`, `eta2_0`, and so on are latent variables, the states at the
first occasion have the mean vector `mu0` and the covariance matrix
`sigma0`, and the states at every later occasion are regressed on the
states at the occasion before, with the intercepts `alpha` and the
process noise covariance `psi`. The free parameters and their labels are
those of
[`SSM2OpenMx()`](https://jeksterslab.github.io/simStateSpace/reference/SSM2OpenMx.md):
every nonzero element is free and every zero is fixed, except in the
matrices in `fixed`. A state without a nonzero or free loading is
defined with the loading `0` on the first observed variable. Occasions
must be equally spaced.

### Continuous time

A continuous-time model (a
[`CTPanel2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/CTPanel2SSM.md)
result or a list of the arguments of
[`SimSSMLinSDEFixed()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMLinSDEFixed.md))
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
cat(SSM2Lavaan(x = ssm, time = 4))
#> model <- "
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
#> "
#> # full information maximum likelihood
#> fit <- lavaan::lavaan(
#>   model = model,
#>   data = data,
#>   missing = "ml"
#> )

# a list of state space parameters
ssm <- list(
  mu0 = 0, sigma0_l = 1, alpha = 0, beta = 0.5, psi_l = 1,
  nu = 0, lambda = 1, theta_l = 0.5
)
code <- SSM2Lavaan(x = ssm, time = 5)
# data <- as.data.frame(sim, long = FALSE)
# eval(parse(text = code))
```
