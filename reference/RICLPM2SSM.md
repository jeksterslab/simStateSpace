# Random Intercept Cross-Lagged Panel Model in State Space Form

This function returns the state space parameters of the random intercept
cross-lagged panel model (RI-CLPM; Hamaker et al., 2015) for \\(k\\)
observed variables, ready for
[`SimSSMFixed()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMFixed.md)
and
[`SimSSMIVary()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMIVary.md).

## Usage

``` r
RICLPM2SSM(mu, sigma_trait_l, beta, psi_l, theta_l = NULL, sigma0_dyn_l = NULL)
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

  Numeric \\(k \times k\\) matrix or `NULL`. Cholesky factor
  (`t(chol(theta))`) of the measurement error covariance matrix. `NULL`
  means no measurement error.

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

The observed scores are the sum of stable traits (random intercepts) and
within-person components that follow a first-order vector
autoregression, \$\$ \mathbf{y}\_{i, t} =
\boldsymbol{\eta}^{\mathrm{trait}}\_{i} +
\boldsymbol{\eta}^{\mathrm{within}}\_{i, t} +
\boldsymbol{\varepsilon}\_{i, t}, \quad
\boldsymbol{\eta}^{\mathrm{within}}\_{i, t} = \boldsymbol{\beta}
\boldsymbol{\eta}^{\mathrm{within}}\_{i, t - 1} +
\boldsymbol{\zeta}\_{i, t}, \$\$ with \\(
\boldsymbol{\eta}^{\mathrm{trait}}\_{i} \sim
\mathcal{N}(\boldsymbol{\mu}, \boldsymbol{\Sigma}\_{\mathrm{trait}})
\\), \\( \boldsymbol{\zeta}\_{i, t} \sim \mathcal{N}(\mathbf{0},
\boldsymbol{\Psi}) \\), and \\( \boldsymbol{\varepsilon}\_{i, t} \sim
\mathcal{N}(\mathbf{0}, \boldsymbol{\Theta}) \\) (zero by default, as in
the RI-CLPM). The state vector stacks the traits and the within-person
components. The traits have an identity transition and no process noise;
the within-person components start at their stationary distribution
(unless `sigma0_dyn_l` is given) and are uncorrelated with the traits.

## References

Hamaker, E. L., Kuiper, R. M., & Grasman, R. P. P. P. (2015). A critique
of the cross-lagged panel model. *Psychological Methods*, *20*(1),
102–116. [doi:10.1037/a0038889](https://doi.org/10.1037/a0038889)

## See also

Other Model Translator Functions:
[`CLPM2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/CLPM2SSM.md),
[`CTPanel2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/CTPanel2SSM.md),
[`GCLM2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/GCLM2SSM.md),
[`LCMSR2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/LCMSR2SSM.md),
[`LCS2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/LCS2SSM.md),
[`STARTS2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/STARTS2SSM.md),
[`SimSSMLCMSR()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMLCMSR.md),
[`SimSSMLCS()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMLCS.md),
[`SimSSMRICLPM()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMRICLPM.md),
[`print.ssmmodel()`](https://jeksterslab.github.io/simStateSpace/reference/print.ssmmodel.md)

## Examples

``` r
ssm <- RICLPM2SSM(
  mu = c(3, 2),
  sigma_trait_l = t(chol(matrix(data = c(1, 0.5, 0.5, 1), nrow = 2))),
  beta = matrix(data = c(0.50, 0.15, 0.10, 0.40), nrow = 2),
  psi_l = t(chol(matrix(data = c(0.5, 0.1, 0.1, 0.5), nrow = 2)))
)
ssm
#> 
#> State space form of the model: riclpm 
#> 
#> States: trait_1, trait_2, within_1, within_2 
#> Dynamic states: within_1, within_2 
#> 
#> mu0
#>  trait_1  trait_2 within_1 within_2 
#>        3        2        0        0 
#> 
#> sigma0_l
#>          trait_1 trait_2 within_1 within_2
#> trait_1      1.0   0.000   0.0000   0.0000
#> trait_2      0.5   0.866   0.0000   0.0000
#> within_1     0.0   0.000   0.8400   0.0000
#> within_2     0.0   0.000   0.2711   0.7571
#> 
#> alpha
#>  trait_1  trait_2 within_1 within_2 
#>        0        0        0        0 
#> 
#> beta
#>          trait_1 trait_2 within_1 within_2
#> trait_1        1       0     0.00      0.0
#> trait_2        0       1     0.00      0.0
#> within_1       0       0     0.50      0.1
#> within_2       0       0     0.15      0.4
#> 
#> psi_l
#>          trait_1 trait_2 within_1 within_2
#> trait_1        0       0   0.0000   0.0000
#> trait_2        0       0   0.0000   0.0000
#> within_1       0       0   0.7071   0.0000
#> within_2       0       0   0.1414   0.6928
#> 
#> nu
#> y_1 y_2 
#>   0   0 
#> 
#> lambda
#>     trait_1 trait_2 within_1 within_2
#> y_1       1       0        1        0
#> y_2       0       1        0        1
#> 
#> theta_l
#>     y_1 y_2
#> y_1   0   0
#> y_2   0   0
sim <- SimSSMFixed(
  n = 5,
  time = 4,
  mu0 = ssm$mu0,
  sigma0_l = ssm$sigma0_l,
  alpha = ssm$alpha,
  beta = ssm$beta,
  psi_l = ssm$psi_l,
  nu = ssm$nu,
  lambda = ssm$lambda,
  theta_l = ssm$theta_l
)
head(as.data.frame(sim))
#>   id time       y1       y2
#> 1  1    0 5.129119 3.977541
#> 2  1    1 5.234772 3.853778
#> 3  1    2 5.079566 3.381174
#> 4  1    3 5.141051 3.642885
#> 5  2    0 3.199138 3.027589
#> 6  2    1 3.647643 1.924886
```
