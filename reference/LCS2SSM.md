# Latent Change Score Model in State Space Form

This function returns the state space parameters of the (multivariate)
dual change score model (McArdle, 2009) for \\(k\\) observed variables,
ready for
[`SimSSMFixed()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMFixed.md)
and
[`SimSSMIVary()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMIVary.md).

## Usage

``` r
LCS2SSM(mu0, sigma0_l, b, psi_l = NULL, theta_l = NULL, slope = TRUE)
```

## Arguments

- mu0:

  Numeric vector of length \\(2k\\) (\\(k\\) with `slope = FALSE`).
  Means of the levels at the first occasion, then of the slopes.

- sigma0_l:

  Numeric \\(2k \times 2k\\) matrix (\\(k \times k\\) with
  `slope = FALSE`). Cholesky factor (`t(chol(sigma0))`) of the
  covariance matrix of the levels at the first occasion and the slopes.

- b:

  Numeric \\(k \times k\\) matrix. Self-feedback (diagonal) and coupling
  (off-diagonal) effects.

- psi_l:

  Numeric \\(k \times k\\) matrix or `NULL`. Cholesky factor
  (`t(chol(psi))`) of the covariance matrix of the innovations of the
  changes. `NULL` means no innovations.

- theta_l:

  Numeric \\(k \times k\\) matrix or `NULL`. Cholesky factor
  (`t(chol(theta))`) of the measurement error covariance matrix. `NULL`
  means no measurement error.

- slope:

  Logical. If `TRUE` (default), the model has constant slopes.

## Value

Returns an object of class `c("<model>", "ssmmodel")`, a list with the
elements

- `mu0`, `sigma0_l`, `alpha`, `beta`, `psi_l`, `nu`, `lambda`,
  `theta_l`: the state space parameters, named as the arguments of
  [`SimSSMFixed()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMFixed.md);

- `states`: names of the states;

- `dynamic`: indices of the dynamic states (the states that carry the
  lagged effects);

- `model`: name of the model;

- `par`: the model parameters as given.

## Details

The latent levels change by a constant slope plus proportional
(self-feedback) and coupling effects of the previous levels, \$\$
\boldsymbol{\eta}^{\mathrm{level}}\_{i, t} =
\boldsymbol{\eta}^{\mathrm{level}}\_{i, t - 1} + \Delta
\boldsymbol{\eta}^{\mathrm{level}}\_{i, t}, \quad \Delta
\boldsymbol{\eta}^{\mathrm{level}}\_{i, t} =
\boldsymbol{\eta}^{\mathrm{slope}}\_{i} + \mathbf{B}
\boldsymbol{\eta}^{\mathrm{level}}\_{i, t - 1} + \boldsymbol{\zeta}\_{i,
t}, \quad \mathbf{y}\_{i, t} = \boldsymbol{\eta}^{\mathrm{level}}\_{i,
t} + \boldsymbol{\varepsilon}\_{i, t} . \$\$ The diagonal of
\\(\mathbf{B}\\) holds the self-feedback effects; \\(B\_{j, l}\\) is the
coupling effect of level \\(l\\) on the change in variable \\(j\\). The
state vector stacks the levels and the slopes; the transition matrix is
\\( \left( \begin{array}{cc} \mathbf{I} + \mathbf{B} & \mathbf{I} \\\\
\mathbf{0} & \mathbf{I} \end{array} \right) \\). With `slope = FALSE`,
the model has no constant slope (the proportional change model). The
initial levels and slopes are given by `mu0` and `sigma0_l`.

## References

McArdle, J. J. (2009). Latent variable modeling of differences and
changes with longitudinal data. *Annual Review of Psychology*, *60*,
577–605.
[doi:10.1146/annurev.psych.60.110707.163612](https://doi.org/10.1146/annurev.psych.60.110707.163612)

## See also

Other Model Translator Functions:
[`CLPM2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/CLPM2SSM.md),
[`CTPanel2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/CTPanel2SSM.md),
[`GCLM2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/GCLM2SSM.md),
[`LCMSR2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/LCMSR2SSM.md),
[`RICLPM2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/RICLPM2SSM.md),
[`STARTS2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/STARTS2SSM.md),
[`SimSSMLCMSR()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMLCMSR.md),
[`SimSSMLCS()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMLCS.md),
[`SimSSMRICLPM()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMRICLPM.md),
[`print.ssmmodel()`](https://jeksterslab.github.io/simStateSpace/reference/print.ssmmodel.md)

## Examples

``` r
LCS2SSM(
  mu0 = c(2, 1, 0.5, 0.4),
  sigma0_l = t(chol(diag(x = c(1, 1, 0.25, 0.25)))),
  b = matrix(data = c(-0.2, 0.2, 0.1, -0.3), nrow = 2),
  theta_l = diag(x = sqrt(0.2), nrow = 2)
)
#> 
#> State space form of the model: lcs 
#> 
#> States: level_1, level_2, slope_1, slope_2 
#> Dynamic states: level_1, level_2 
#> 
#> mu0
#> level_1 level_2 slope_1 slope_2 
#>     2.0     1.0     0.5     0.4 
#> 
#> sigma0_l
#>         level_1 level_2 slope_1 slope_2
#> level_1       1       0     0.0     0.0
#> level_2       0       1     0.0     0.0
#> slope_1       0       0     0.5     0.0
#> slope_2       0       0     0.0     0.5
#> 
#> alpha
#> level_1 level_2 slope_1 slope_2 
#>       0       0       0       0 
#> 
#> beta
#>         level_1 level_2 slope_1 slope_2
#> level_1     0.8     0.1       1       0
#> level_2     0.2     0.7       0       1
#> slope_1     0.0     0.0       1       0
#> slope_2     0.0     0.0       0       1
#> 
#> psi_l
#>         level_1 level_2 slope_1 slope_2
#> level_1       0       0       0       0
#> level_2       0       0       0       0
#> slope_1       0       0       0       0
#> slope_2       0       0       0       0
#> 
#> nu
#> y_1 y_2 
#>   0   0 
#> 
#> lambda
#>     level_1 level_2 slope_1 slope_2
#> y_1       1       0       0       0
#> y_2       0       1       0       0
#> 
#> theta_l
#>        y_1    y_2
#> y_1 0.4472 0.0000
#> y_2 0.0000 0.4472
```
