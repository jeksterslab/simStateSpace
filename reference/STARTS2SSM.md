# Stable Trait, Autoregressive Trait, and State Model in State Space Form

This function returns the state space parameters of the (multivariate)
stable trait, autoregressive trait, and state model (STARTS; Kenny &
Zautra, 1995, 2001) for \\(k\\) observed variables, ready for
[`SimSSMFixed()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMFixed.md)
and
[`SimSSMIVary()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMIVary.md).

## Usage

``` r
STARTS2SSM(mu, sigma_trait_l, beta, psi_l, theta_l, sigma0_dyn_l = NULL)
```

## Arguments

- mu:

  Numeric vector of length \\(k\\). Means of the traits (the grand means
  of the observed variables).

- sigma_trait_l:

  Numeric \\(k \times k\\) matrix. Cholesky factor
  (`t(chol(sigma_trait))`) of the covariance matrix of the traits.

- beta:

  Numeric \\(k \times k\\) matrix. Autoregressive and cross-lagged
  effects of the dynamic states.

- psi_l:

  Numeric \\(k \times k\\) matrix. Cholesky factor (`t(chol(psi))`) of
  the process noise covariance matrix of the dynamic states.

- theta_l:

  Numeric \\(k \times k\\) matrix. Cholesky factor (`t(chol(theta))`) of
  the covariance matrix of the states.

- sigma0_dyn_l:

  Numeric matrix or `NULL`. Cholesky factor of the covariance matrix of
  the dynamic states at the first occasion. `NULL` (default) uses their
  stationary covariance matrix, which requires a stable `beta`.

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

The observed scores are the sum of stable traits, autoregressive traits
that follow a first-order vector autoregression (cross-lagged effects
sit at this level), and states (occasion-specific variance), \$\$
\mathbf{y}\_{i, t} = \boldsymbol{\eta}^{\mathrm{trait}}\_{i} +
\boldsymbol{\eta}^{\mathrm{ar}}\_{i, t} + \boldsymbol{\varepsilon}\_{i,
t}, \quad \boldsymbol{\eta}^{\mathrm{ar}}\_{i, t} = \boldsymbol{\beta}
\boldsymbol{\eta}^{\mathrm{ar}}\_{i, t - 1} + \boldsymbol{\zeta}\_{i,
t}, \$\$ with the state variance \\( \boldsymbol{\varepsilon}\_{i, t}
\sim \mathcal{N}(\mathbf{0}, \boldsymbol{\Theta}) \\). The state space
form is that of
[`RICLPM2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/RICLPM2SSM.md)
with a nonzero \\(\boldsymbol{\Theta}\\).

## References

Kenny, D. A., & Zautra, A. (1995). The trait-state-error model for
multiwave data. *Journal of Consulting and Clinical Psychology*,
*63*(1), 52–59.
[doi:10.1037/0022-006X.63.1.52](https://doi.org/10.1037/0022-006X.63.1.52)

Kenny, D. A., & Zautra, A. (2001). Trait-state models for longitudinal
data. In L. M. Collins & A. G. Sayer (Eds.), *New methods for the
analysis of change* (pp. 243–263). American Psychological Association.
[doi:10.1037/10409-008](https://doi.org/10.1037/10409-008)

## See also

Other Model Translator Functions:
[`CLPM2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/CLPM2SSM.md),
[`CTPanel2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/CTPanel2SSM.md),
[`GCLM2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/GCLM2SSM.md),
[`LCMSR2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/LCMSR2SSM.md),
[`LCS2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/LCS2SSM.md),
[`RICLPM2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/RICLPM2SSM.md),
[`SimSSMLCMSR()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMLCMSR.md),
[`SimSSMLCS()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMLCS.md),
[`SimSSMRICLPM()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMRICLPM.md),
[`print.ssmmodel()`](https://jeksterslab.github.io/simStateSpace/reference/print.ssmmodel.md)

## Examples

``` r
ssm <- STARTS2SSM(
  mu = 3,
  sigma_trait_l = sqrt(0.5),
  beta = 0.6,
  psi_l = sqrt(0.32),
  theta_l = sqrt(0.3)
)
ssm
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
