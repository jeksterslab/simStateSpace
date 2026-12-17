# OpenMx Code for a State Space Model

This function writes the R code that fits a state space model to
long-format data with `OpenMx`. The values in `x` are the starting
values.

## Usage

``` r
SSM2OpenMx(x, data = "data", fixed = "lambda")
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
`time`, `y1`, `y2`, and so on, sorted by `id` and `time`, as
[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) returns
for simulated data. It creates the model (`model`) and fits it (`fit`).
Run it with `eval(parse(text = code))`, or write it to a file with
[`cat()`](https://rdrr.io/r/base/cat.html) and edit it. `OpenMx` is not
needed to write the code.

### Free parameters

For the result of a translator (for example,
[`RICLPM2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/RICLPM2SSM.md)),
the free parameters and their labels are those described in
[`SSM2Lavaan()`](https://jeksterslab.github.io/simStateSpace/reference/SSM2Lavaan.md),
with `phi` and `sigma` for
[`CTPanel2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/CTPanel2SSM.md).

For a list of the arguments of
[`SimSSMFixed()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMFixed.md)
or
[`SimSSMLinSDEFixed()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMLinSDEFixed.md),
every nonzero element is free and every zero is fixed, except in the
matrices in `fixed`, which are held at their values. Covariance matrices
are labeled without the `_l` of their Cholesky factors. The function
does not check that the model is identified.

The elements of the covariance matrices are free without bounds, so in
small samples the estimates can be improper (for example, a negative
variance).

### Discrete time

All individuals are in one data set. `OpenMx` predicts each row from the
row before, so on the first row of each individual (`first` is 1) the
transition matrix is zero, the intercept is the initial mean, and the
noise is the initial covariance matrix. This starts the Kalman filter
again for every individual and gives the first occasion the initial
condition of the model. Occasions must be equally spaced; give a missed
occasion a row with missing values.

### Continuous time

Each individual is a group, with time counted from the individual's
first occasion. `time` must be in the unit of `phi` (data simulated with
[`SimSSMFixed()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMFixed.md)
from a
[`CTPanel2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/CTPanel2SSM.md)
result count occasions: multiply `time` by `delta_t`). Intervals can be
irregular.

## References

Hunter, M. D. (2018). State space modeling in an open source, modular,
structural equation modeling environment. *Structural Equation Modeling:
A Multidisciplinary Journal*, *25*(2), 307–324.
[doi:10.1080/10705511.2017.1369354](https://doi.org/10.1080/10705511.2017.1369354)

## See also

Other Model Fitting Syntax Functions:
[`SSM2Dynr()`](https://jeksterslab.github.io/simStateSpace/reference/SSM2Dynr.md),
[`SSM2Lavaan()`](https://jeksterslab.github.io/simStateSpace/reference/SSM2Lavaan.md)

## Author

Ivan Jacob Agaloos Pesigan

## Examples

``` r
# a translator's result
ssm <- CLPM2SSM(
  mu = c(3, 2),
  beta = matrix(data = c(0.50, 0.15, 0.10, 0.40), nrow = 2),
  psi_l = t(chol(matrix(data = c(0.5, 0.1, 0.1, 0.5), nrow = 2)))
)
cat(SSM2OpenMx(x = ssm))
#> observed <- c("y1", "y2")
#> states <- c("process_1", "process_2")
#> mx_matrices <- list(
#>   OpenMx::mxMatrix(
#>     type = "Full",
#>     nrow = 2,
#>     ncol = 1,
#>     free = FALSE,
#>     values = matrix(
#>       data = c(
#>         0,
#>         0
#>       ),
#>       nrow = 2,
#>       byrow = TRUE
#>     ),
#>     name = "mu0"
#>   ),
#>   OpenMx::mxMatrix(
#>     type = "Full",
#>     nrow = 2,
#>     ncol = 2,
#>     free = matrix(
#>       data = c(
#>         TRUE, TRUE,
#>         TRUE, TRUE
#>       ),
#>       nrow = 2,
#>       byrow = TRUE
#>     ),
#>     values = matrix(
#>       data = c(
#>         0.705657, 0.22776,
#>         0.22776, 0.646677
#>       ),
#>       nrow = 2,
#>       byrow = TRUE
#>     ),
#>     labels = matrix(
#>       data = c(
#>         "sigma0_dyn_1_1", "sigma0_dyn_2_1",
#>         "sigma0_dyn_2_1", "sigma0_dyn_2_2"
#>       ),
#>       nrow = 2,
#>       byrow = TRUE
#>     ),
#>     name = "sigma0"
#>   ),
#>   OpenMx::mxMatrix(
#>     type = "Full",
#>     nrow = 2,
#>     ncol = 1,
#>     free = FALSE,
#>     values = matrix(
#>       data = c(
#>         0,
#>         0
#>       ),
#>       nrow = 2,
#>       byrow = TRUE
#>     ),
#>     name = "alpha"
#>   ),
#>   OpenMx::mxMatrix(
#>     type = "Full",
#>     nrow = 2,
#>     ncol = 2,
#>     free = matrix(
#>       data = c(
#>         TRUE, TRUE,
#>         TRUE, TRUE
#>       ),
#>       nrow = 2,
#>       byrow = TRUE
#>     ),
#>     values = matrix(
#>       data = c(
#>         0.5, 0.1,
#>         0.15, 0.4
#>       ),
#>       nrow = 2,
#>       byrow = TRUE
#>     ),
#>     labels = matrix(
#>       data = c(
#>         "beta_1_1", "beta_1_2",
#>         "beta_2_1", "beta_2_2"
#>       ),
#>       nrow = 2,
#>       byrow = TRUE
#>     ),
#>     name = "beta"
#>   ),
#>   OpenMx::mxMatrix(
#>     type = "Full",
#>     nrow = 2,
#>     ncol = 2,
#>     free = matrix(
#>       data = c(
#>         TRUE, TRUE,
#>         TRUE, TRUE
#>       ),
#>       nrow = 2,
#>       byrow = TRUE
#>     ),
#>     values = matrix(
#>       data = c(
#>         0.5, 0.1,
#>         0.1, 0.5
#>       ),
#>       nrow = 2,
#>       byrow = TRUE
#>     ),
#>     labels = matrix(
#>       data = c(
#>         "psi_1_1", "psi_2_1",
#>         "psi_2_1", "psi_2_2"
#>       ),
#>       nrow = 2,
#>       byrow = TRUE
#>     ),
#>     name = "psi"
#>   ),
#>   OpenMx::mxMatrix(
#>     type = "Full",
#>     nrow = 2,
#>     ncol = 1,
#>     free = matrix(
#>       data = c(
#>         TRUE,
#>         TRUE
#>       ),
#>       nrow = 2,
#>       byrow = TRUE
#>     ),
#>     values = matrix(
#>       data = c(
#>         3,
#>         2
#>       ),
#>       nrow = 2,
#>       byrow = TRUE
#>     ),
#>     labels = matrix(
#>       data = c(
#>         "mu_1",
#>         "mu_2"
#>       ),
#>       nrow = 2,
#>       byrow = TRUE
#>     ),
#>     name = "nu"
#>   ),
#>   OpenMx::mxMatrix(
#>     type = "Full",
#>     nrow = 2,
#>     ncol = 2,
#>     free = FALSE,
#>     values = matrix(
#>       data = c(
#>         1, 0,
#>         0, 1
#>       ),
#>       nrow = 2,
#>       byrow = TRUE
#>     ),
#>     dimnames = list(observed, states),
#>     name = "lambda"
#>   ),
#>   OpenMx::mxMatrix(
#>     type = "Full",
#>     nrow = 2,
#>     ncol = 2,
#>     free = FALSE,
#>     values = matrix(
#>       data = c(
#>         0, 0,
#>         0, 0
#>       ),
#>       nrow = 2,
#>       byrow = TRUE
#>     ),
#>     name = "theta"
#>   ),
#>   OpenMx::mxMatrix(
#>     type = "Unit",
#>     nrow = 1,
#>     ncol = 1,
#>     name = "u"
#>   )
#> )
#> # first is 1 on the first row of each individual, 0 on the others
#> mx_data <- data[, observed, drop = FALSE]
#> mx_data$first <- as.numeric(!duplicated(data$id))
#> model <- OpenMx::mxModel(
#>   model = "ssm",
#>   mx_matrices,
#>   OpenMx::mxMatrix(
#>     type = "Full",
#>     nrow = 1,
#>     ncol = 1,
#>     free = FALSE,
#>     labels = "data.first",
#>     name = "first"
#>   ),
#>   # the first row of each individual has the initial condition
#>   OpenMx::mxAlgebra(
#>     expression = (1 - first[1, 1]) * beta,
#>     name = "A"
#>   ),
#>   OpenMx::mxAlgebra(
#>     expression = first[1, 1] * mu0 + (1 - first[1, 1]) * alpha,
#>     name = "B"
#>   ),
#>   OpenMx::mxAlgebra(
#>     expression = first[1, 1] * sigma0 + (1 - first[1, 1]) * psi,
#>     name = "Q"
#>   ),
#>   # not used: the first row does not depend on them
#>   OpenMx::mxMatrix(
#>     type = "Zero",
#>     nrow = 2,
#>     ncol = 1,
#>     name = "x0"
#>   ),
#>   OpenMx::mxMatrix(
#>     type = "Iden",
#>     nrow = 2,
#>     ncol = 2,
#>     name = "P0"
#>   ),
#>   OpenMx::mxExpectationStateSpace(
#>     A = "A",
#>     B = "B",
#>     C = "lambda",
#>     D = "nu",
#>     Q = "Q",
#>     R = "theta",
#>     x0 = "x0",
#>     P0 = "P0",
#>     u = "u"
#>   ),
#>   OpenMx::mxFitFunctionML(),
#>   OpenMx::mxData(
#>     observed = mx_data,
#>     type = "raw"
#>   )
#> )
#> # retries from perturbed starting values only if the first run fails
#> fit <- OpenMx::mxTryHard(
#>   model = model,
#>   extraTries = 5,
#>   silent = TRUE
#> )

# a list of state space parameters
ssm <- list(
  mu0 = 0, sigma0_l = 1, alpha = 0, beta = 0.5, psi_l = 1,
  nu = 0, lambda = 1, theta_l = 0.5
)
code <- SSM2OpenMx(x = ssm, fixed = c("lambda", "sigma0"))
# eval(parse(text = code))
```
