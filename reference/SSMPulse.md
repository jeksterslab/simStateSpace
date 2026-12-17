# Pulse Response of a State Space Model

This function returns the effect of a one-time unit shift (a pulse) in
the dynamic state of each variable on the expected value of each
observed variable `lag` occasions later.

## Usage

``` r
SSMPulse(x, lag = 1, std = FALSE)
```

## Arguments

- x:

  List with the elements `beta`, `lambda`, `sigma0_l`, and `dynamic`,
  for example, the result of a translator such as
  [`RICLPM2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/RICLPM2SSM.md).

- lag:

  Positive integer vector. Number of occasions after the pulse.

- std:

  Logical. If `TRUE`, standardize the effects; every dynamic state needs
  a positive variance.

## Value

Returns a data frame with the columns `lag`, `from` (the variable whose
dynamic state is shifted), `to` (the observed variable), and `effect`.

## Details

The effect of a unit pulse in the dynamic state of variable \\(j\\) at
occasion \\(t\\) on observed variable \\(l\\) at occasion \\(t + h\\) is
\$\$ \tau\_{l j}(h) = \left\[ \boldsymbol{\Lambda}
\boldsymbol{\beta}^{h} \right\]\_{l, d\_{j}}, \$\$ where \\(d\_{j}\\) is
the index of the dynamic state of variable \\(j\\) (element `dynamic` of
a translator's result). Traits, levels, slopes, and occasion-specific
terms are not shifted. In a model sampled at a constant interval
\\(\Delta t\\), \\(\boldsymbol{\beta}^{h} = \exp(\boldsymbol{\Phi} h
\Delta t)\\). Because the effects are defined by variable, they can be
compared across models. With `std = TRUE`, each effect is multiplied by
\\(\sigma\_{d\_{j}} / \sigma\_{d\_{l}}\\), the standard deviations of
the dynamic states at the first occasion (their stationary standard
deviations, unless the model was given `sigma0_dyn_l`).

## See also

Other Population Value Functions:
[`SSMMomentsWide()`](https://jeksterslab.github.io/simStateSpace/reference/SSMMomentsWide.md),
[`SSMPseudoTrue()`](https://jeksterslab.github.io/simStateSpace/reference/SSMPseudoTrue.md),
[`print.ssmpseudotrue()`](https://jeksterslab.github.io/simStateSpace/reference/print.ssmpseudotrue.md)

## Examples

``` r
ssm <- RICLPM2SSM(
  mu = c(3, 2),
  sigma_trait_l = t(chol(matrix(data = c(1, 0.5, 0.5, 1), nrow = 2))),
  beta = matrix(data = c(0.50, 0.15, 0.10, 0.40), nrow = 2),
  psi_l = t(chol(matrix(data = c(0.5, 0.1, 0.1, 0.5), nrow = 2)))
)
SSMPulse(x = ssm, lag = 1:3)
#>    lag from to  effect
#> 1    1   y1 y1 0.50000
#> 2    1   y1 y2 0.15000
#> 3    1   y2 y1 0.10000
#> 4    1   y2 y2 0.40000
#> 5    2   y1 y1 0.26500
#> 6    2   y1 y2 0.13500
#> 7    2   y2 y1 0.09000
#> 8    2   y2 y2 0.17500
#> 9    3   y1 y1 0.14600
#> 10   3   y1 y2 0.09375
#> 11   3   y2 y1 0.06250
#> 12   3   y2 y2 0.08350
```
