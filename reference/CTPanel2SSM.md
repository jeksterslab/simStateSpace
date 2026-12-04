# Continuous-Time Panel Model with Traits in State Space Form

This function returns the state space parameters of a continuous-time
panel model: stable traits plus within-person components that follow an
Ornstein-Uhlenbeck process, observed with measurement error, for \\(k\\)
observed variables. The discrete-time parameters at the interval
`delta_t` are ready for
[`SimSSMFixed()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMFixed.md);
the continuous-time parameters (element `linsde`) are ready for
[`SimSSMLinSDEFixed()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMLinSDEFixed.md),
which also takes irregular intervals.

## Usage

``` r
CTPanel2SSM(
  mu,
  sigma_trait_l,
  phi,
  sigma_l,
  theta_l = NULL,
  delta_t = 1,
  sigma0_dyn_l = NULL
)
```

## Arguments

- mu:

  Numeric vector of length \\(k\\). Means of the traits (the grand means
  of the observed variables).

- sigma_trait_l:

  Numeric \\(k \times k\\) matrix. Cholesky factor
  (`t(chol(sigma_trait))`) of the covariance matrix of the traits.

- phi:

  Numeric \\(k \times k\\) matrix. Drift matrix of the within-person
  components.

- sigma_l:

  Numeric \\(k \times k\\) matrix. Cholesky factor (`t(chol(sigma))`) of
  the diffusion covariance matrix of the within-person components.

- theta_l:

  Numeric \\(k \times k\\) matrix or `NULL`. Cholesky factor
  (`t(chol(theta))`) of the measurement error covariance matrix. `NULL`
  means no measurement error.

- delta_t:

  Positive number. Time interval of the discrete-time parameters.

- sigma0_dyn_l:

  Numeric matrix or `NULL`. Cholesky factor of the covariance matrix of
  the dynamic states at the first occasion. `NULL` (default) uses their
  stationary covariance matrix, which requires a stable `beta`.

## Value

Returns the list of
[`RICLPM2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/RICLPM2SSM.md)
(class `c("ctpanel", "ssmmodel")`), with the discrete-time parameters at
`delta_t`, plus

- `delta_t`: the time interval;

- `linsde`: a list with `iota`, `phi`, and `sigma_l` of the full state
  vector (arguments of
  [`SimSSMLinSDEFixed()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMLinSDEFixed.md)).

## Details

\$\$ \mathbf{y}\_{i}(t) = \boldsymbol{\eta}^{\mathrm{trait}}\_{i} +
\boldsymbol{\eta}^{\mathrm{within}}\_{i}(t) +
\boldsymbol{\varepsilon}\_{i}(t), \quad \mathrm{d}
\boldsymbol{\eta}^{\mathrm{within}}\_{i}(t) = \boldsymbol{\Phi}
\boldsymbol{\eta}^{\mathrm{within}}\_{i}(t) \mathrm{d}t +
\boldsymbol{\Sigma}^{\frac{1}{2}} \mathrm{d}\mathbf{W}\_{i}(t) . \$\$
The traits have zero drift and no diffusion. The exact discretization at
`delta_t` follows
[`LinSDE2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/LinSDE2SSM.md).
The within-person components start at their stationary distribution
(unless `sigma0_dyn_l` is given), which requires a Hurwitz `phi`.

## See also

Other Model Translator Functions:
[`CLPM2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/CLPM2SSM.md),
[`GCLM2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/GCLM2SSM.md),
[`LCMSR2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/LCMSR2SSM.md),
[`LCS2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/LCS2SSM.md),
[`RICLPM2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/RICLPM2SSM.md),
[`STARTS2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/STARTS2SSM.md),
[`SimSSMLCMSR()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMLCMSR.md),
[`SimSSMLCS()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMLCS.md),
[`SimSSMRICLPM()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMRICLPM.md),
[`print.ssmmodel()`](https://jeksterslab.github.io/simStateSpace/reference/print.ssmmodel.md)

## Examples

``` r
ssm <- CTPanel2SSM(
  mu = c(0, 0),
  sigma_trait_l = diag(x = 0.5, nrow = 2),
  phi = matrix(data = c(-0.7, 0.2, 0.1, -0.7), nrow = 2),
  sigma_l = diag(x = 0.8, nrow = 2),
  theta_l = diag(x = 0.4, nrow = 2),
  delta_t = 0.5
)
ssm
#> 
#> State space form of the model: ctpanel 
#> 
#> States: trait_1, trait_2, within_1, within_2 
#> Dynamic states: within_1, within_2 
#> 
#> mu0
#>  trait_1  trait_2 within_1 within_2 
#>        0        0        0        0 
#> 
#> sigma0_l
#>          trait_1 trait_2 within_1 within_2
#> trait_1      0.5     0.0   0.0000   0.0000
#> trait_2      0.0     0.5   0.0000   0.0000
#> within_1     0.0     0.0   0.6868   0.0000
#> within_2     0.0     0.0   0.1487   0.6813
#> 
#> alpha
#>  trait_1  trait_2 within_1 within_2 
#>        0        0        0        0 
#> 
#> beta
#>          trait_1 trait_2 within_1 within_2
#> trait_1        1       0   0.0000   0.0000
#> trait_2        0       1   0.0000   0.0000
#> within_1       0       0   0.7065   0.0353
#> within_2       0       0   0.0705   0.7065
#> 
#> psi_l
#>          trait_1 trait_2 within_1 within_2
#> trait_1        0       0   0.0000   0.0000
#> trait_2        0       0   0.0000   0.0000
#> within_1       0       0   0.4802   0.0000
#> within_2       0       0   0.0318   0.4797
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
#> y_1 0.4 0.0
#> y_2 0.0 0.4
#> 
#> delta_t: 0.5 
# irregular intervals
sim <- SimSSMLinSDEFixed(
  n = 5,
  time = 4,
  delta_t = c(0.5, 1.5, 0.75),
  mu0 = ssm$mu0,
  sigma0_l = ssm$sigma0_l,
  iota = ssm$linsde$iota,
  phi = ssm$linsde$phi,
  sigma_l = ssm$linsde$sigma_l,
  nu = ssm$nu,
  lambda = ssm$lambda,
  theta_l = ssm$theta_l
)
head(as.data.frame(sim))
#>   id time           y1         y2
#> 1  1 0.00  0.001849802 -1.3444391
#> 2  1 0.50  0.088526833 -0.6616742
#> 3  1 2.00  0.022293993 -0.9039847
#> 4  1 2.75  0.157858115 -1.2366112
#> 5  2 0.00 -0.734754681 -0.0785105
#> 6  2 0.50  0.417662586  0.5128535
```
