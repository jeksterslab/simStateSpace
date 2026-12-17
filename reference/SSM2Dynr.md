# dynr Code for a State Space Model

This function writes the R code that fits a state space model to
long-format data with `dynr`. The values in `x` are the starting values.

## Usage

``` r
SSM2Dynr(x, data = "data", fixed = "lambda")
```

## Arguments

- x:

  Result of a translator such as
  [`RICLPM2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/RICLPM2SSM.md),
  or a list with the arguments of
  [`SimSSMFixed()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMFixed.md)
  (`mu0`, `sigma0_l`, `alpha`, `beta`, `psi_l`, `nu`, `lambda`,
  `theta_l`) or of
  [`SimSSMLinSDEFixed()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMLinSDEFixed.md)
  (`iota`, `phi`, and `sigma_l` instead of `alpha`, `beta`, and
  `psi_l`).

- data:

  Character string. Name of the data frame in the code. It cannot be a
  name that the code assigns, such as `"model"` or `"fit"`.

- fixed:

  Character vector. Used only when `x` is a list: names of the vectors
  and matrices to hold at their values (covariance matrices without
  `_l`, for example `"sigma0"`). The default holds the factor loadings
  (`"lambda"`).

## Value

Returns a character string. Print it with
[`cat()`](https://rdrr.io/r/base/cat.html).

## Details

The code needs a data frame in long format with the columns `id`,
`time`, `y1`, `y2`, and so on, as
[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) returns
for simulated data. It creates the model (`model`) and fits it (`fit`).
Run it with `eval(parse(text = code))`, or write it to a file with
[`cat()`](https://rdrr.io/r/base/cat.html) and edit it. `dynr` is not
needed to write the code; to run it, `dynr` needs a C compiler and the
GNU Scientific Library. The C file of the model goes to the temporary
folder. `dynr.cook()` stops with "cannot open the connection" when the
name of a folder in the path of that file ends in "c"; restart R to get
a new temporary folder.

The free parameters and their labels are those described in
[`SSM2OpenMx()`](https://jeksterslab.github.io/simStateSpace/reference/SSM2OpenMx.md).
In continuous time, `time` must be in the unit of `phi`, and the
intervals can be irregular; `dynr` solves the differential equations
numerically. In discrete time, occasions must be equally spaced.

For the general cross-lagged model
([`GCLM2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/GCLM2SSM.md)),
the parameters are the elements of `psi_l`, the Cholesky factor of
`psi`: the shocks have unit variances, and `psi_l` is in the loadings
and in the dynamic equations. The process noise covariance matrix of
this model is also part of the initial covariance matrix, and `dynr`
reports wrong estimates of a covariance matrix that is used in both
places. The code computes `psi` from the estimates after the fit.

A process noise or measurement error variance fixed at 1 is written as
1.00000001: `dynr` does not evaluate the model correctly when the fixed
variance is exactly 1.

## References

Ou, L., Hunter, M. D., & Chow, S.-M. (2019). What's for dynr: A package
for linear and nonlinear dynamic modeling in R. *The R Journal*,
*11*(1), 91–111.
[doi:10.32614/RJ-2019-012](https://doi.org/10.32614/RJ-2019-012)

## See also

Other Model Fitting Syntax Functions:
[`SSM2Lavaan()`](https://jeksterslab.github.io/simStateSpace/reference/SSM2Lavaan.md),
[`SSM2OpenMx()`](https://jeksterslab.github.io/simStateSpace/reference/SSM2OpenMx.md)

## Author

Ivan Jacob Agaloos Pesigan

## Examples

``` r
ssm <- CLPM2SSM(
  mu = c(3, 2),
  beta = matrix(data = c(0.50, 0.15, 0.10, 0.40), nrow = 2),
  psi_l = t(chol(matrix(data = c(0.5, 0.1, 0.1, 0.5), nrow = 2)))
)
cat(SSM2Dynr(x = ssm))
#> dynr_data <- dynr::dynr.data(
#>   dataframe = data,
#>   id = "id",
#>   time = "time",
#>   observed = c("y1", "y2")
#> )
#> dynr_initial <- dynr::prep.initial(
#>   values.inistate = matrix(
#>     data = c(
#>       0,
#>       0
#>     ),
#>     nrow = 2,
#>     byrow = TRUE
#>   ),
#>   params.inistate = matrix(
#>     data = c(
#>       "fixed",
#>       "fixed"
#>     ),
#>     nrow = 2,
#>     byrow = TRUE
#>   ),
#>   values.inicov = matrix(
#>     data = c(
#>       0.705657, 0.22776,
#>       0.22776, 0.646677
#>     ),
#>     nrow = 2,
#>     byrow = TRUE
#>   ),
#>   params.inicov = matrix(
#>     data = c(
#>       "sigma0_dyn_1_1", "sigma0_dyn_2_1",
#>       "sigma0_dyn_2_1", "sigma0_dyn_2_2"
#>     ),
#>     nrow = 2,
#>     byrow = TRUE
#>   )
#> )
#> dynr_measurement <- dynr::prep.measurement(
#>   values.load = matrix(
#>     data = c(
#>       1, 0,
#>       0, 1
#>     ),
#>     nrow = 2,
#>     byrow = TRUE
#>   ),
#>   params.load = matrix(
#>     data = c(
#>       "fixed", "fixed",
#>       "fixed", "fixed"
#>     ),
#>     nrow = 2,
#>     byrow = TRUE
#>   ),
#>   values.int = matrix(
#>     data = c(
#>       3,
#>       2
#>     ),
#>     nrow = 2,
#>     byrow = TRUE
#>   ),
#>   params.int = matrix(
#>     data = c(
#>       "mu_1",
#>       "mu_2"
#>     ),
#>     nrow = 2,
#>     byrow = TRUE
#>   ),
#>   state.names = c("process_1", "process_2"),
#>   obs.names = c("y1", "y2")
#> )
#> dynr_dynamics <- dynr::prep.formulaDynamics(
#>   formula = list(
#>     process_1 ~ beta_1_1 * process_1 + beta_1_2 * process_2,
#>     process_2 ~ beta_2_1 * process_1 + beta_2_2 * process_2
#>   ),
#>   startval = c(
#>     beta_1_1 = 0.5,
#>     beta_2_1 = 0.15,
#>     beta_1_2 = 0.1,
#>     beta_2_2 = 0.4
#>   ),
#>   isContinuousTime = FALSE
#> )
#> dynr_noise <- dynr::prep.noise(
#>   values.latent = matrix(
#>     data = c(
#>       0.5, 0.1,
#>       0.1, 0.5
#>     ),
#>     nrow = 2,
#>     byrow = TRUE
#>   ),
#>   params.latent = matrix(
#>     data = c(
#>       "psi_1_1", "psi_2_1",
#>       "psi_2_1", "psi_2_2"
#>     ),
#>     nrow = 2,
#>     byrow = TRUE
#>   ),
#>   values.observed = matrix(
#>     data = c(
#>       0, 0,
#>       0, 0
#>     ),
#>     nrow = 2,
#>     byrow = TRUE
#>   ),
#>   params.observed = matrix(
#>     data = c(
#>       "fixed", "fixed",
#>       "fixed", "fixed"
#>     ),
#>     nrow = 2,
#>     byrow = TRUE
#>   )
#> )
#> model <- dynr::dynr.model(
#>   data = dynr_data,
#>   initial = dynr_initial,
#>   measurement = dynr_measurement,
#>   dynamics = dynr_dynamics,
#>   noise = dynr_noise,
#>   outfile = tempfile(fileext = ".c")
#> )
#> fit <- dynr::dynr.cook(
#>   model,
#>   verbose = FALSE
#> )
# eval(parse(text = SSM2Dynr(x = ssm)))
```
