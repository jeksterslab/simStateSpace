# Implied Wide-Format Moments of a State Space Model

This function returns the exact model-implied mean vector and covariance
matrix of the observed variables over `time` occasions (wide format),
from the state space parameters (for example, the result of a translator
such as
[`RICLPM2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/RICLPM2SSM.md)).

## Usage

``` r
SSMMomentsWide(x, time, delta_t = NULL)
```

## Arguments

- x:

  List with the elements `mu0`, `sigma0_l`, `alpha`, `beta`, `psi_l`,
  `nu`, `lambda`, and `theta_l`, for example, the result of a translator
  such as
  [`RICLPM2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/RICLPM2SSM.md).

- time:

  Positive integer. Number of occasions (at least 2).

- delta_t:

  Numeric vector of length `time - 1` or `NULL`. Intervals between
  occasions, for continuous-time models. `NULL` (default) uses the
  discrete-time parameters of `x`.

## Value

Returns a list with the elements

- `mean`: Numeric vector of length \\(k \times\\) `time`.

- `cov`: Numeric matrix.

The order is time-major: `y1_1`, ..., `yk_1`, `y1_2`, ..., where `yj_t`
is variable `j` at occasion `t`.

## Details

The moments of the states follow the recursions \$\$ \mathbb{E} \left(
\boldsymbol{\eta}\_{t} \right) = \boldsymbol{\alpha}\_{t} +
\boldsymbol{\beta}\_{t} \mathbb{E} \left( \boldsymbol{\eta}\_{t - 1}
\right), \quad \mathrm{Cov} \left( \boldsymbol{\eta}\_{t} \right) =
\boldsymbol{\beta}\_{t} \mathrm{Cov} \left( \boldsymbol{\eta}\_{t - 1}
\right) \boldsymbol{\beta}\_{t}^{\prime} + \boldsymbol{\Psi}\_{t}, \$\$
starting from \\(\boldsymbol{\mu}\_{0}\\) and
\\(\boldsymbol{\Sigma}\_{0}\\) at the first occasion, and \\(
\mathrm{Cov} \left( \boldsymbol{\eta}\_{s}, \boldsymbol{\eta}\_{t}
\right) = \boldsymbol{\beta}\_{s} \cdots \boldsymbol{\beta}\_{t + 1}
\mathrm{Cov} \left( \boldsymbol{\eta}\_{t} \right) \\) for \\(s \> t\\).
The observed moments are \\( \boldsymbol{\nu} + \boldsymbol{\Lambda}
\mathbb{E}(\boldsymbol{\eta}\_{t}) \\) and \\( \boldsymbol{\Lambda}
\mathrm{Cov} \left( \boldsymbol{\eta}\_{s}, \boldsymbol{\eta}\_{t}
\right) \boldsymbol{\Lambda}^{\prime} \\), plus
\\(\boldsymbol{\Theta}\\) when \\(s = t\\). With `delta_t = NULL`, the
parameters are the same at every occasion. With a vector `delta_t`, `x`
needs the continuous-time form (element `linsde`, as in
[`CTPanel2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/CTPanel2SSM.md)),
and each interval is discretized exactly with
[`LinSDE2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/LinSDE2SSM.md).

## See also

Other Population Value Functions:
[`SSMPseudoTrue()`](https://jeksterslab.github.io/simStateSpace/reference/SSMPseudoTrue.md),
[`SSMPulse()`](https://jeksterslab.github.io/simStateSpace/reference/SSMPulse.md),
[`print.ssmpseudotrue()`](https://jeksterslab.github.io/simStateSpace/reference/print.ssmpseudotrue.md)

## Examples

``` r
ssm <- RICLPM2SSM(
  mu = c(3, 2),
  sigma_trait_l = t(chol(matrix(data = c(1, 0.5, 0.5, 1), nrow = 2))),
  beta = matrix(data = c(0.50, 0.15, 0.10, 0.40), nrow = 2),
  psi_l = t(chol(matrix(data = c(0.5, 0.1, 0.1, 0.5), nrow = 2)))
)
SSMMomentsWide(x = ssm, time = 3)
#> $mean
#> y1_1 y2_1 y1_2 y2_2 y1_3 y2_3 
#>    3    2    3    2    3    2 
#> 
#> $cov
#>           y1_1      y2_1      y1_2      y2_2      y1_3      y2_3
#> y1_1 1.7056570 0.7277597 1.3756045 0.6969524 1.2074975 0.6351216
#> y2_1 0.7277597 1.6466767 0.6785475 1.2928346 0.6185572 1.1439160
#> y1_2 1.3756045 0.6785475 1.7056570 0.7277597 1.3756045 0.6969524
#> y2_2 0.6969524 1.2928346 0.7277597 1.6466767 0.6785475 1.2928346
#> y1_3 1.2074975 0.6185572 1.3756045 0.6785475 1.7056570 0.7277597
#> y2_3 0.6351216 1.1439160 0.6969524 1.2928346 0.7277597 1.6466767
#> 
```
