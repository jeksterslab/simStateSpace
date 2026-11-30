# The Vector Autoregressive Model

## Overview

The vector autoregressive (VAR) model describes how a set of variables
measured repeatedly on the same person carry over and influence each
other from one occasion to the next. For example, today’s stress may
predict tomorrow’s stress (carry-over), and today’s stress may also
predict tomorrow’s negative affect (cross-lagged effect).

This tutorial does three things:

1.  It writes the first-order VAR model as a state space model.
2.  It simulates data from the model with
    [`SimSSMVARFixed()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMVARFixed.md),
    with every individual sharing the same parameters.
3.  It fits the model to the simulated data with the `dynr` and `OpenMx`
    packages and compares both sets of estimates with the values used to
    simulate the data.

No prior knowledge of state space models is needed. A state space model
has two parts: a measurement model that links what we observe to
underlying (latent) states, and a dynamic model that describes how those
states change over time. In the VAR model, the variables are assumed to
be measured without error, so the measurement part is simple, and all
the interest is in the dynamics.

## Model

The measurement model is given by \boldsymbol{y}\_{i, t} =
\boldsymbol{\eta}\_{i, t} where \boldsymbol{y}\_{i, t} represents a
vector of observed variables and \boldsymbol{\eta}\_{i, t} a vector of
latent variables for individual i and time t. Since the observed and
latent variables are equal, we only generate data from the dynamic
structure.

The dynamic structure is given by \boldsymbol{\eta}\_{i, t} =
\boldsymbol{\alpha} + \boldsymbol{\beta} \boldsymbol{\eta}\_{i, t - 1} +
\boldsymbol{\zeta}\_{i, t}, \quad \mathrm{with} \quad
\boldsymbol{\zeta}\_{i, t} \sim \mathcal{N} \left( \boldsymbol{0},
\boldsymbol{\Psi} \right) where \boldsymbol{\eta}\_{i, t},
\boldsymbol{\eta}\_{i, t - 1}, and \boldsymbol{\zeta}\_{i, t} are random
variables, and \boldsymbol{\alpha}, \boldsymbol{\beta}, and
\boldsymbol{\Psi} are model parameters. Here, \boldsymbol{\eta}\_{i, t}
is a vector of latent variables at time t and individual i,
\boldsymbol{\eta}\_{i, t - 1} represents a vector of latent variables at
time t - 1 and individual i, and \boldsymbol{\zeta}\_{i, t} represents a
vector of dynamic noise at time t and individual i. \boldsymbol{\alpha}
denotes a vector of intercepts, \boldsymbol{\beta} a matrix of
autoregression and cross regression coefficients, and \boldsymbol{\Psi}
the covariance matrix of \boldsymbol{\zeta}\_{i, t}.

In words, each variable at time t is a weighted sum of all the variables
at time t - 1, plus an intercept and a random shock. The weights are the
elements of \boldsymbol{\beta}:

- A diagonal element \beta\_{jj} is the autoregressive effect, how much
  of variable j carries over to the next occasion. Values closer to 1
  mean the variable changes slowly (high inertia).
- An off-diagonal element \beta\_{jk} is the cross-lagged effect of
  variable k at time t - 1 on variable j at time t. Note the order: the
  row is the outcome, the column is the predictor.

The shocks \boldsymbol{\zeta}\_{i, t} stand for everything that moves
the variables that the model does not explain, for example, events that
happen between occasions. For the process to settle around a stable
mean, all eigenvalues of \boldsymbol{\beta} must have modulus less than
1.

An alternative representation of the dynamic noise is given by
\boldsymbol{\zeta}\_{i, t} = \boldsymbol{\Psi}^{\frac{1}{2}}
\boldsymbol{z}\_{i, t}, \quad \mathrm{with} \quad \boldsymbol{z}\_{i, t}
\sim \mathcal{N} \left( \boldsymbol{0}, \boldsymbol{I} \right) where
\left( \boldsymbol{\Psi}^{\frac{1}{2}} \right) \left(
\boldsymbol{\Psi}^{\frac{1}{2}} \right)^{\prime} = \boldsymbol{\Psi} .
This is how the noise is simulated: independent standard normal draws
\boldsymbol{z}\_{i, t} are multiplied by a square root of
\boldsymbol{\Psi}. The functions in `simStateSpace` take this square
root, the lower triangular Cholesky factor of \boldsymbol{\Psi}, as the
argument `psi_l`.

### Diagram

![State space diagram of the VAR model.](fig-vignettes-var-ssm.png)

State space diagram of the VAR model.

The fitted model in state space form, for the first two occasions (t =
0, 1); later occasions repeat t = 1. Every parameter the model estimates
is drawn, including those that are zero in this example. The observed
variables (squares) are the state, \boldsymbol{y}\_{t} =
\boldsymbol{\eta}\_{t}, so \boldsymbol{\Lambda} is the identity matrix
and there is no measurement error; the triangle is the constant 1. The
arrows between occasions are the elements of \boldsymbol{\beta}: the
horizontal arrows are the autoregressive effects and the diagonal arrows
the cross-lagged effects. In this example, Y\_{1} affects Y\_{2} and
Y\_{3}, and Y\_{2} affects Y\_{3}; \beta\_{12}, \beta\_{13}, and
\beta\_{23} are zero. \zeta\_{j, 1} is the process noise, with variances
\psi\_{jj} and covariances \psi\_{jk} (zero in this example). The arrows
from the triangle at t = 1 are the intercepts \alpha\_{j} (zero in this
example). A loop on a variable is its variance and a curved two-headed
arrow a covariance. At t = 0, the initial condition
\boldsymbol{\eta}\_{0} \sim \mathcal{N} \left( \boldsymbol{\mu}\_{0},
\boldsymbol{\Sigma}\_{0} \right) gives the means \mu\_{Y\_{j, 0}} (the
arrows from the triangle) and the variances \sigma\_{jj} and covariances
\sigma\_{jk} of the variables.
[`SimSSMVARFixed()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMVARFixed.md)
takes `beta`, `mu0`, and the Cholesky factors of \boldsymbol{\Psi} and
\boldsymbol{\Sigma}\_{0} (`psi_l` and `sigma0_l`).

## Data Generation

### Notation

Let t = 200 be the number of time points and n = 10 be the number of
individuals.

Let the initial condition \boldsymbol{\eta}\_{0} be given by

\boldsymbol{\eta}\_{0} \sim \mathcal{N} \left( \boldsymbol{\mu}\_{0},
\boldsymbol{\Sigma}\_{0} \right)

\boldsymbol{\mu}\_{0} = \left( \begin{array}{c} 0 \\\\ 0 \\\\ 0 \\\\
\end{array} \right)

\boldsymbol{\Sigma}\_{0} = \left( \begin{array}{ccc} 0.1960784 &
0.1183232 & 0.0298539 \\\\ 0.1183232 & 0.3437711 & 0.1381855 \\\\
0.0298539 & 0.1381855 & 0.2663828 \\\\ \end{array} \right) .

Let the constant vector \boldsymbol{\alpha} be given by

\boldsymbol{\alpha} = \left( \begin{array}{c} 0 \\\\ 0 \\\\ 0 \\\\
\end{array} \right) .

Let the transition matrix \boldsymbol{\beta} be given by

\boldsymbol{\beta} = \left( \begin{array}{ccc} 0.7 & 0 & 0 \\\\ 0.5 &
0.6 & 0 \\\\ -0.1 & 0.4 & 0.5 \\\\ \end{array} \right) .

Read the columns as predictors and the rows as outcomes. Each variable
carries over to the next occasion (autoregressive effects 0.7, 0.6, and
0.5). In addition, \eta\_{1} predicts later \eta\_{2} (0.5), \eta\_{2}
predicts later \eta\_{3} (0.4), and \eta\_{1} has a small negative
effect on later \eta\_{3} (-0.1). Because \boldsymbol{\beta} is lower
triangular, its eigenvalues are its diagonal elements, all less than 1,
so the process is stable.

Let the dynamic process noise \boldsymbol{\Psi} be given by

\boldsymbol{\Psi} = \left( \begin{array}{ccc} 0.1 & 0 & 0 \\\\ 0 & 0.1 &
0 \\\\ 0 & 0 & 0.1 \\\\ \end{array} \right) .

The initial condition describes where each individual starts. Here, the
mean vector and covariance matrix of \boldsymbol{\eta}\_{0} are the
model-implied mean and covariance of the stable process, computed with
[`SSMMeanEta()`](https://jeksterslab.github.io/simStateSpace/reference/SSMMeanEta.md)
and
[`SSMCovEta()`](https://jeksterslab.github.io/simStateSpace/reference/SSMCovEta.md),
so the data are stationary from the first time point.

### R Function Arguments

The simulation functions take covariance matrices as lower triangular
Cholesky factors (the arguments ending in `_l`).

\
`n`\
`#> [1] 10`\
`time`\
`#> [1] 200`\
`mu0`\
`#> [1] 0 0 0`\
`sigma0`\
`#>            [,1]      [,2]       [,3]`\
`#> [1,] 0.19607843 0.1183232 0.02985385`\
`#> [2,] 0.11832319 0.3437711 0.13818551`\
`#> [3,] 0.02985385 0.1381855 0.26638284`\
`sigma0_l`` ``# sigma0_l <- t(chol(sigma0))`\
`#>            [,1]      [,2]     [,3]`\
`#> [1,] 0.44280744 0.0000000 0.000000`\
`#> [2,] 0.26721139 0.5218900 0.000000`\
`#> [3,] 0.06741949 0.2302597 0.456966`\
`alpha`\
`#> [1] 0 0 0`\
`beta`\
`#>      [,1] [,2] [,3]`\
`#> [1,]  0.7  0.0  0.0`\
`#> [2,]  0.5  0.6  0.0`\
`#> [3,] -0.1  0.4  0.5`\
`psi`\
`#>      [,1] [,2] [,3]`\
`#> [1,]  0.1  0.0  0.0`\
`#> [2,]  0.0  0.1  0.0`\
`#> [3,]  0.0  0.0  0.1`\
`psi_l`` ``# psi_l <- t(chol(psi))`\
`#>           [,1]      [,2]      [,3]`\
`#> [1,] 0.3162278 0.0000000 0.0000000`\
`#> [2,] 0.0000000 0.3162278 0.0000000`\
`#> [3,] 0.0000000 0.0000000 0.3162278`

### Visualizing the Dynamics Without Process Noise (n = 5 with Different Initial Condition)

To see what \boldsymbol{\beta} alone does, we first simulate five
individuals with the process noise set to zero. Each individual starts
at a different point, and the trajectories return to the mean at a speed
set by \boldsymbol{\beta}.

![](fig-vignettes-var-no-error-var-1.png)![](fig-vignettes-var-no-error-var-2.png)![](fig-vignettes-var-no-error-var-3.png)

### Using the `SimSSMVARFixed` Function from the `simStateSpace` Package to Simulate Data

Now we add the process noise and simulate the full data set.
[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) returns
the data in long format, one row per individual and time point, with the
columns `id`, `time`, `y1`, `y2`, and `y3`.

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`simStateSpace`](https://github.com/jeksterslab/simStateSpace)`)`\
`sim`` ``<-`` `[`SimSSMVARFixed`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMVARFixed.md)`(`\
`  n ``=`` ``n``,`\
`  time ``=`` ``time``,`\
`  mu0 ``=`` ``mu0``,`\
`  sigma0_l ``=`` ``sigma0_l``,`\
`  alpha ``=`` ``alpha``,`\
`  beta ``=`` ``beta``,`\
`  psi_l ``=`` ``psi_l`\
`)`\
`data`` ``<-`` `[`as.data.frame`](https://rdrr.io/r/base/as.data.frame.html)`(``sim``)`\
[`head`](https://rdrr.io/r/utils/head.html)`(``data``)`\
`#>   id time          y1          y2          y3`\
`#> 1  1    0 -0.81728749  0.01319023  0.57975035`\
`#> 2  1    1 -0.62264147 -0.94877859  0.54422379`\
`#> 3  1    2 -0.06731464 -0.69530903 -0.09626706`\
`#> 4  1    3 -0.09174342 -0.44804477 -0.27983813`\
`#> 5  1    4 -0.04104160 -0.72769549 -0.19238403`\
`#> 6  1    5  0.18907246 -0.81602072 -0.73831208`\
[`summary`](https://rdrr.io/r/base/summary.html)`(``data``)`\
`#>        id            time              y1                 y2          `\
`#>  Min.   : 1.0   Min.   :  0.00   Min.   :-1.56057   Min.   :-1.82387  `\
`#>  1st Qu.: 3.0   1st Qu.: 49.75   1st Qu.:-0.32629   1st Qu.:-0.41733  `\
`#>  Median : 5.5   Median : 99.50   Median :-0.03242   Median :-0.03901  `\
`#>  Mean   : 5.5   Mean   : 99.50   Mean   :-0.03181   Mean   :-0.02456  `\
`#>  3rd Qu.: 8.0   3rd Qu.:149.25   3rd Qu.: 0.26432   3rd Qu.: 0.35497  `\
`#>  Max.   :10.0   Max.   :199.00   Max.   : 1.56537   Max.   : 1.99368  `\
`#>        y3           `\
`#>  Min.   :-1.774215  `\
`#>  1st Qu.:-0.354106  `\
`#>  Median : 0.015030  `\
`#>  Mean   : 0.009726  `\
`#>  3rd Qu.: 0.364646  `\
`#>  Max.   : 1.522946`\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``sim``)`

![](fig-vignettes-var-error-var-1.png)![](fig-vignettes-var-error-var-2.png)![](fig-vignettes-var-error-var-3.png)

## Model Fitting

The same simulated data are fitted with two programs that estimate state
space models by maximum likelihood with the Kalman filter: `dynr` and
`OpenMx`. The section Population Values and Estimates compares their
estimates with the population values.

### dynr

We fit the model with `dynr`, which estimates state space models by
maximum likelihood using the Kalman filter. A `dynr` model is built from
pieces that match the equations above: the data, the initial condition,
the measurement model, the dynamic model, and the noise. Each parameter
gets a name (for example, `beta_2_1` for \beta\_{21}), and the same name
used in two places means one shared parameter. The starting values are
set to the population values for convenience; with real data, they would
be rough guesses.

#### Prepare Data

Tell `dynr` which columns hold the individual, the time, and the
observed variables.

\
`dynr_data`` ``<-`` ``dynr``::`[`dynr.data`](https://rdrr.io/pkg/dynr/man/dynr.data.html)`(`\
`  data ``=`` ``data``,`\
`  id ``=`` ``"id"``,`\
`  time ``=`` ``"time"``,`\
`  observed ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"y1"``, ``"y2"``, ``"y3"``)`\
`)`

#### Prepare Initial Condition

The mean \boldsymbol{\mu}\_{0} and covariance \boldsymbol{\Sigma}\_{0}
of the initial state are estimated. The covariance matrix is symmetric,
so `sigma0_2_1` appears both above and below the diagonal.

\
`dynr_initial`` ``<-`` ``dynr``::`[`prep.initial`](https://rdrr.io/pkg/dynr/man/prep.initial.html)`(`\
`  values.inistate ``=`` ``mu0``,`\
`  params.inistate ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"mu0_1_1"``, ``"mu0_2_1"``, ``"mu0_3_1"``)``,`\
`  values.inicov ``=`` ``sigma0``,`\
`  params.inicov ``=`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(`\
`    data ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(`\
`      ``"sigma0_1_1"``, ``"sigma0_2_1"``, ``"sigma0_3_1"``,`\
`      ``"sigma0_2_1"``, ``"sigma0_2_2"``, ``"sigma0_3_2"``,`\
`      ``"sigma0_3_1"``, ``"sigma0_3_2"``, ``"sigma0_3_3"`\
`    ``)``,`\
`    nrow ``=`` ``3`\
`  ``)`\
`)`

#### Prepare Measurement Model

The measurement model \boldsymbol{y}\_{i, t} = \boldsymbol{\eta}\_{i, t}
is an identity matrix of loadings, with no free parameters (`"fixed"`).

\
`dynr_measurement`` ``<-`` ``dynr``::`[`prep.measurement`](https://rdrr.io/pkg/dynr/man/prep.measurement.html)`(`\
`  values.load ``=`` `[`diag`](https://rdrr.io/r/base/diag.html)`(``3``)``,`\
`  params.load ``=`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(``data ``=`` ``"fixed"``, nrow ``=`` ``3``, ncol ``=`` ``3``)``,`\
`  state.names ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"eta_1"``, ``"eta_2"``, ``"eta_3"``)``,`\
`  obs.names ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"y1"``, ``"y2"``, ``"y3"``)`\
`)`

#### Prepare Dynamic Process

Each formula is one row of the dynamic equation: the intercept
\alpha\_{j} plus the effects \beta\_{jk} of the three variables at the
previous occasion. `isContinuousTime = FALSE` makes this a discrete-time
model.

\
`dynr_dynamics`` ``<-`` ``dynr``::`[`prep.formulaDynamics`](https://rdrr.io/pkg/dynr/man/prep.formulaDynamics.html)`(`\
`  formula ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(`\
`    ``eta_1`` ``~`` ``alpha_1_1`` ``*`` ``1`` ``+`` ``beta_1_1`` ``*`` ``eta_1`` ``+`` ``beta_1_2`` ``*`` ``eta_2`` ``+`` ``beta_1_3`` ``*`` ``eta_3``,`\
`    ``eta_2`` ``~`` ``alpha_2_1`` ``*`` ``1`` ``+`` ``beta_2_1`` ``*`` ``eta_1`` ``+`` ``beta_2_2`` ``*`` ``eta_2`` ``+`` ``beta_2_3`` ``*`` ``eta_3``,`\
`    ``eta_3`` ``~`` ``alpha_3_1`` ``*`` ``1`` ``+`` ``beta_3_1`` ``*`` ``eta_1`` ``+`` ``beta_3_2`` ``*`` ``eta_2`` ``+`` ``beta_3_3`` ``*`` ``eta_3`\
`  ``)``,`\
`  startval ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(`\
`    alpha_1_1 ``=`` ``alpha``[``1``]``, alpha_2_1 ``=`` ``alpha``[``2``]``, alpha_3_1 ``=`` ``alpha``[``3``]``,`\
`    beta_1_1 ``=`` ``beta``[``1``, ``1``]``, beta_1_2 ``=`` ``beta``[``1``, ``2``]``, beta_1_3 ``=`` ``beta``[``1``, ``3``]``,`\
`    beta_2_1 ``=`` ``beta``[``2``, ``1``]``, beta_2_2 ``=`` ``beta``[``2``, ``2``]``, beta_2_3 ``=`` ``beta``[``2``, ``3``]``,`\
`    beta_3_1 ``=`` ``beta``[``3``, ``1``]``, beta_3_2 ``=`` ``beta``[``3``, ``2``]``, beta_3_3 ``=`` ``beta``[``3``, ``3``]`\
`  ``)``,`\
`  isContinuousTime ``=`` ``FALSE`\
`)`

#### Prepare Process Noise

The latent noise covariance \boldsymbol{\Psi} is estimated. The
measurement error covariance is fixed at zero, because the variables are
measured without error in this model.

\
`dynr_noise`` ``<-`` ``dynr``::`[`prep.noise`](https://rdrr.io/pkg/dynr/man/prep.noise.html)`(`\
`  values.latent ``=`` ``psi``,`\
`  params.latent ``=`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(`\
`    data ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(`\
`      ``"psi_1_1"``, ``"psi_2_1"``, ``"psi_3_1"``,`\
`      ``"psi_2_1"``, ``"psi_2_2"``, ``"psi_3_2"``,`\
`      ``"psi_3_1"``, ``"psi_3_2"``, ``"psi_3_3"`\
`    ``)``,`\
`    nrow ``=`` ``3`\
`  ``)``,`\
`  values.observed ``=`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(``data ``=`` ``0``, nrow ``=`` ``3``, ncol ``=`` ``3``)``,`\
`  params.observed ``=`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(``data ``=`` ``"fixed"``, nrow ``=`` ``3``, ncol ``=`` ``3``)`\
`)`

#### Prepare the Model

The pieces are put together into one model. `dynr` writes the model as C
code to `outfile` and compiles it. The plot below shows the model
equations with the parameter names.

\
`model`` ``<-`` ``dynr``::`[`dynr.model`](https://rdrr.io/pkg/dynr/man/dynr.model.html)`(`\
`  data ``=`` ``dynr_data``,`\
`  initial ``=`` ``dynr_initial``,`\
`  measurement ``=`` ``dynr_measurement``,`\
`  dynamics ``=`` ``dynr_dynamics``,`\
`  noise ``=`` ``dynr_noise``,`\
`  outfile ``=`` ``"var.c"`\
`)`

![](fig-vignettes-var-model-var-1.png)

#### Fit the Model

\
`results`` ``<-`` ``dynr``::`[`dynr.cook`](https://rdrr.io/pkg/dynr/man/dynr.cook.html)`(`\
`  ``model``,`\
`  debug_flag ``=`` ``TRUE``,`\
`  verbose ``=`` ``FALSE`\
`)`\
`#> [1] "Get ready!!!!"`\
`#> using C compiler: 'gcc (Ubuntu 15.2.0-16ubuntu1) 15.2.0'`\
`#> Optimization function called.`\
`#> Starting Hessian calculation ...`\
`#> Finished Hessian calculation.`\
`#> Original exit flag:  3 `\
`#> Modified exit flag:  3 `\
`#> Optimization terminated successfully: ftol_rel or ftol_abs was reached. `\
`#> Original fitted parameters:  -0.009659021 0.006326407 0.01105055 0.6699005 `\
`#> 0.02336719 -0.008557283 0.4980157 0.610462 -0.01641327 -0.1277804 0.4459828 `\
`#> 0.4777827 -2.325915 -0.05106317 -0.02204618 -2.285971 -0.02170302 -2.31359 `\
`#> -0.1263982 -0.03301659 0.2370182 -1.476343 0.545595 0.1225164 -1.285094 `\
`#> 0.3734002 -1.972366 `\
`#> `\
`#> Transformed fitted parameters:  -0.009659021 0.006326407 0.01105055 0.6699005 `\
`#> 0.02336719 -0.008557283 0.4980157 0.610462 -0.01641327 -0.1277804 0.4459828 `\
`#> 0.4777827 0.09769403 -0.004988567 -0.00215378 0.10193 -0.002096681 0.09900091 `\
`#> -0.1263982 -0.03301659 0.2370182 0.2284717 0.124653 0.02799153 0.3446345 `\
`#> 0.1185637 0.1811258 `\
`#> `\
`#> Doing end processing`\
`#> Successful trial`\
`#> Total Time: 23.31372 `\
`#> Backend Time: 22.83968`

#### Summary

The summary lists each estimate with its standard error, t value,
confidence interval, and p value.

\
[`summary`](https://rdrr.io/r/base/summary.html)`(``results``)`\
`#> Coefficients:`\
`#>              Estimate Std. Error t value   ci.lower   ci.upper`\
`#> alpha_1_1  -0.0096590  0.0070306  -1.374 -0.0234387  0.0041207`\
`#> alpha_2_1   0.0063264  0.0071814   0.881 -0.0077489  0.0204017`\
`#> alpha_3_1   0.0110505  0.0070775   1.561 -0.0028210  0.0249221`\
`#> beta_1_1    0.6699005  0.0181374  36.935  0.6343519  0.7054491`\
`#> beta_1_2    0.0233672  0.0149704   1.561 -0.0059743  0.0527087`\
`#> beta_1_3   -0.0085573  0.0150748  -0.568 -0.0381033  0.0209887`\
`#> beta_2_1    0.4980157  0.0185265  26.881  0.4617044  0.5343270`\
`#> beta_2_2    0.6104620  0.0152916  39.921  0.5804911  0.6404329`\
`#> beta_2_3   -0.0164133  0.0153981  -1.066 -0.0465931  0.0137665`\
`#> beta_3_1   -0.1277804  0.0182585  -6.998 -0.1635664 -0.0919944`\
`#> beta_3_2    0.4459828  0.0150703  29.594  0.4164456  0.4755200`\
`#> beta_3_3    0.4777827  0.0151753  31.484  0.4480397  0.5075257`\
`#> psi_1_1     0.0976940  0.0030971  31.544  0.0916239  0.1037642`\
`#> psi_2_1    -0.0049886  0.0022398  -2.227 -0.0093784 -0.0005987`\
`#> psi_3_1    -0.0021538  0.0022051  -0.977 -0.0064757  0.0021682`\
`#> psi_2_2     0.1019300  0.0032314  31.544  0.0955966  0.1082634`\
`#> psi_3_2    -0.0020967  0.0022524  -0.931 -0.0065112  0.0023178`\
`#> psi_3_3     0.0990009  0.0031385  31.544  0.0928495  0.1051523`\
`#> mu0_1_1    -0.1263982  0.1511578  -0.836 -0.4226621  0.1698657`\
`#> mu0_2_1    -0.0330166  0.1856371  -0.178 -0.3968587  0.3308255`\
`#> mu0_3_1     0.2370182  0.1345857   1.761 -0.0267649  0.5008013`\
`#> sigma0_1_1  0.2284717  0.1021756   2.236  0.0282111  0.4287322`\
`#> sigma0_2_1  0.1246530  0.0970984   1.284 -0.0656563  0.3149623`\
`#> sigma0_3_1  0.0279915  0.0649334   0.431 -0.0992755  0.1552586`\
`#> sigma0_2_2  0.3446345  0.1541006   2.236  0.0426029  0.6466661`\
`#> sigma0_3_2  0.1185637  0.0874296   1.356 -0.0527952  0.2899225`\
`#> sigma0_3_3  0.1811258  0.0809938   2.236  0.0223808  0.3398708`\
`#>                       Pr(>|t|)    `\
`#> alpha_1_1               0.0848 .  `\
`#> alpha_2_1               0.1892    `\
`#> alpha_3_1               0.0593 .  `\
`#> beta_1_1   <0.0000000000000002 ***`\
`#> beta_1_2                0.0594 .  `\
`#> beta_1_3                0.2852    `\
`#> beta_2_1   <0.0000000000000002 ***`\
`#> beta_2_2   <0.0000000000000002 ***`\
`#> beta_2_3                0.1433    `\
`#> beta_3_1   <0.0000000000000002 ***`\
`#> beta_3_2   <0.0000000000000002 ***`\
`#> beta_3_3   <0.0000000000000002 ***`\
`#> psi_1_1    <0.0000000000000002 ***`\
`#> psi_2_1                 0.0130 *  `\
`#> psi_3_1                 0.1644    `\
`#> psi_2_2    <0.0000000000000002 ***`\
`#> psi_3_2                 0.1760    `\
`#> psi_3_3    <0.0000000000000002 ***`\
`#> mu0_1_1                 0.2016    `\
`#> mu0_2_1                 0.4294    `\
`#> mu0_3_1                 0.0392 *  `\
`#> sigma0_1_1              0.0127 *  `\
`#> sigma0_2_1              0.0997 .  `\
`#> sigma0_3_1              0.3332    `\
`#> sigma0_2_2              0.0127 *  `\
`#> sigma0_3_2              0.0876 .  `\
`#> sigma0_3_3              0.0127 *  `\
`#> ---`\
`#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1`\
`#> `\
`#> -2 log-likelihood value at convergence = 3198.61`\
`#> AIC = 3252.61`\
`#> BIC = 3403.83`

### OpenMx: State Space Model

`OpenMx` (Neale et al., 2016) fits the same state space model with its
own Kalman filter
([`OpenMx::mxExpectationStateSpace()`](https://rdrr.io/pkg/OpenMx/man/mxExpectationStateSpace.html);
Hunter (2018)). Its matrices have the names used in engineering: `A` is
the transition matrix \boldsymbol{\beta}, `B` holds the intercepts of
the dynamic model, `C` is the loading matrix \boldsymbol{\Lambda}, `D`
holds the intercepts of the measurement model, `Q` is the process noise
covariance matrix, and `R` is the measurement error covariance matrix.
The parameter labels are the dynr names; as in dynr, a label used in two
places is one shared parameter, and the starting values are the
population values.

Two details differ from dynr. First, OpenMx reads the data as a single
time series. To start the filter again at the first occasion of every
individual, each individual gets a group, and all groups use the
matrices of one parent model, so every individual has the same
parameters. Second, OpenMx starts the filter one occasion before the
first row, so the first row has the state mean \boldsymbol{A}
\boldsymbol{x}\_{0} + \boldsymbol{B} \boldsymbol{u} and the state
covariance \boldsymbol{A} \boldsymbol{P}\_{0} \boldsymbol{A}^{\prime} +
\boldsymbol{Q}, with the constant input \boldsymbol{u} = 1. Setting
\boldsymbol{x}\_{0} = \boldsymbol{A}^{-1} \left( \boldsymbol{\mu}\_{0} -
\boldsymbol{B} \boldsymbol{u} \right) and \boldsymbol{P}\_{0} =
\boldsymbol{A}^{-1} \left( \boldsymbol{\Sigma}\_{0} - \boldsymbol{Q}
\right) \left( \boldsymbol{A}^{-1} \right)^{\prime} gives the first
occasion the initial condition of the model, so the likelihood is the
same as in dynr. This needs an invertible \boldsymbol{A}, which holds
here.

Each matrix is an
[`OpenMx::mxMatrix()`](https://rdrr.io/pkg/OpenMx/man/mxMatrix.html)
object. `free` marks the free elements, `labels` holds their dynr names
(`NA` for a fixed element), and `values` holds the starting values of
the free elements and the values of the fixed ones. The rows of `C` are
the observed variables and its columns are the states, as OpenMx needs.

The matrices of the model, with the dynr labels. The loadings are an
identity matrix, and there is no measurement error (`R` is zero).

\
`observed`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"y1"``, ``"y2"``, ``"y3"``)`\
`states`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"eta_1"``, ``"eta_2"``, ``"eta_3"``)`\
`labels_beta`` ``<-`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(`\
`  data ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(`\
`    ``"beta_1_1"``, ``"beta_2_1"``, ``"beta_3_1"``,`\
`    ``"beta_1_2"``, ``"beta_2_2"``, ``"beta_3_2"``,`\
`    ``"beta_1_3"``, ``"beta_2_3"``, ``"beta_3_3"`\
`  ``)``,`\
`  nrow ``=`` ``3`\
`)`\
`labels_psi`` ``<-`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(`\
`  data ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(`\
`    ``"psi_1_1"``, ``"psi_2_1"``, ``"psi_3_1"``,`\
`    ``"psi_2_1"``, ``"psi_2_2"``, ``"psi_3_2"``,`\
`    ``"psi_3_1"``, ``"psi_3_2"``, ``"psi_3_3"`\
`  ``)``,`\
`  nrow ``=`` ``3`\
`)`\
`labels_sigma0`` ``<-`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(`\
`  data ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(`\
`    ``"sigma0_1_1"``, ``"sigma0_2_1"``, ``"sigma0_3_1"``,`\
`    ``"sigma0_2_1"``, ``"sigma0_2_2"``, ``"sigma0_3_2"``,`\
`    ``"sigma0_3_1"``, ``"sigma0_3_2"``, ``"sigma0_3_3"`\
`  ``)``,`\
`  nrow ``=`` ``3`\
`)`\
`mx_a`` ``<-`` ``OpenMx``::`[`mxMatrix`](https://rdrr.io/pkg/OpenMx/man/mxMatrix.html)`(`\
`  type ``=`` ``"Full"``,`\
`  nrow ``=`` ``3``,`\
`  ncol ``=`` ``3``,`\
`  free ``=`` ``TRUE``,`\
`  values ``=`` ``beta``,`\
`  labels ``=`` ``labels_beta``,`\
`  name ``=`` ``"A"`\
`)`\
`mx_b`` ``<-`` ``OpenMx``::`[`mxMatrix`](https://rdrr.io/pkg/OpenMx/man/mxMatrix.html)`(`\
`  type ``=`` ``"Full"``,`\
`  nrow ``=`` ``3``,`\
`  ncol ``=`` ``1``,`\
`  free ``=`` ``TRUE``,`\
`  values ``=`` ``alpha``,`\
`  labels ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"alpha_1_1"``, ``"alpha_2_1"``, ``"alpha_3_1"``)``,`\
`  name ``=`` ``"B"`\
`)`\
`mx_c`` ``<-`` ``OpenMx``::`[`mxMatrix`](https://rdrr.io/pkg/OpenMx/man/mxMatrix.html)`(`\
`  type ``=`` ``"Full"``,`\
`  nrow ``=`` ``3``,`\
`  ncol ``=`` ``3``,`\
`  free ``=`` ``FALSE``,`\
`  values ``=`` `[`diag`](https://rdrr.io/r/base/diag.html)`(``3``)``,`\
`  dimnames ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(``observed``, ``states``)``,`\
`  name ``=`` ``"C"`\
`)`\
`mx_d`` ``<-`` ``OpenMx``::`[`mxMatrix`](https://rdrr.io/pkg/OpenMx/man/mxMatrix.html)`(`\
`  type ``=`` ``"Full"``,`\
`  nrow ``=`` ``3``,`\
`  ncol ``=`` ``1``,`\
`  free ``=`` ``FALSE``,`\
`  values ``=`` ``0``,`\
`  name ``=`` ``"D"`\
`)`\
`mx_q`` ``<-`` ``OpenMx``::`[`mxMatrix`](https://rdrr.io/pkg/OpenMx/man/mxMatrix.html)`(`\
`  type ``=`` ``"Full"``,`\
`  nrow ``=`` ``3``,`\
`  ncol ``=`` ``3``,`\
`  free ``=`` ``TRUE``,`\
`  values ``=`` ``psi``,`\
`  labels ``=`` ``labels_psi``,`\
`  name ``=`` ``"Q"`\
`)`\
`mx_r`` ``<-`` ``OpenMx``::`[`mxMatrix`](https://rdrr.io/pkg/OpenMx/man/mxMatrix.html)`(`\
`  type ``=`` ``"Full"``,`\
`  nrow ``=`` ``3``,`\
`  ncol ``=`` ``3``,`\
`  free ``=`` ``FALSE``,`\
`  values ``=`` ``0``,`\
`  name ``=`` ``"R"`\
`)`\
`mx_mu0`` ``<-`` ``OpenMx``::`[`mxMatrix`](https://rdrr.io/pkg/OpenMx/man/mxMatrix.html)`(`\
`  type ``=`` ``"Full"``,`\
`  nrow ``=`` ``3``,`\
`  ncol ``=`` ``1``,`\
`  free ``=`` ``TRUE``,`\
`  values ``=`` ``mu0``,`\
`  labels ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"mu0_1_1"``, ``"mu0_2_1"``, ``"mu0_3_1"``)``,`\
`  name ``=`` ``"mu0"`\
`)`\
`mx_sigma0`` ``<-`` ``OpenMx``::`[`mxMatrix`](https://rdrr.io/pkg/OpenMx/man/mxMatrix.html)`(`\
`  type ``=`` ``"Full"``,`\
`  nrow ``=`` ``3``,`\
`  ncol ``=`` ``3``,`\
`  free ``=`` ``TRUE``,`\
`  values ``=`` ``sigma0``,`\
`  labels ``=`` ``labels_sigma0``,`\
`  name ``=`` ``"sigma0"`\
`)`

Each individual gets a group. Every group has the same expectation,
whose matrices are those of the parent model (`var.A`, and so on), and
its own data and fit function. The parent model holds the matrices, the
constant input `u`, the algebras for \boldsymbol{x}\_{0} and
\boldsymbol{P}\_{0}, and the groups; its multigroup fit function adds
the log-likelihoods of the groups.
[`OpenMx::mxTryHard()`](https://rdrr.io/pkg/OpenMx/man/mxTryHard.html)
retries from perturbed starting values only if the first run fails.

``` r
mx_u <- OpenMx::mxMatrix(
  type = "Unit",
  nrow = 1,
  ncol = 1,
  name = "u"
)
# the first occasion gets the initial condition of the model
mx_x0 <- OpenMx::mxAlgebra(
  expression = solve(A) %*% (mu0 - B %*% u),
  name = "x0"
)
mx_p0 <- OpenMx::mxAlgebra(
  expression = solve(A) %*% (sigma0 - Q) %*% t(solve(A)),
  name = "P0"
)
# every group uses the matrices of the parent model
mx_expectation <- OpenMx::mxExpectationStateSpace(
  A = "var.A",
  B = "var.B",
  C = "var.C",
  D = "var.D",
  Q = "var.Q",
  R = "var.R",
  x0 = "var.x0",
  P0 = "var.P0",
  u = "var.u"
)
persons <- split(
  x = data[, observed, drop = FALSE],
  f = data[, "id"]
)
groups <- paste0("id_", names(persons))
mx_groups <- lapply(
  X = seq_along(persons),
  FUN = function(i) {
    OpenMx::mxModel(
      name = groups[i],
      mx_expectation,
      OpenMx::mxFitFunctionML(),
      OpenMx::mxData(
        observed = persons[[i]],
        type = "raw"
      )
    )
  }
)
mx_ssm <- OpenMx::mxModel(
  name = "var",
  mx_a,
  mx_b,
  mx_c,
  mx_d,
  mx_q,
  mx_r,
  mx_mu0,
  mx_sigma0,
  mx_u,
  mx_x0,
  mx_p0,
  mx_groups,
  OpenMx::mxFitFunctionMultigroup(groups = groups)
)
# retries from perturbed starting values only if the first run fails
fit_mx_ssm <- OpenMx::mxTryHard(
  model = mx_ssm,
  extraTries = 5,
  silent = TRUE
)
#> 
Beginning initial fit attempt
Fit attempt 0, fit=3198.60930025862, new current best! (was 3229.82555207821)
                                                                             
#> 
#>  Solution found!  Final fit=3198.6093 (started at 3229.8256)  (1 attempt(s): 1 valid, 0 errors)
summary(fit_mx_ssm)
#> Summary of var 
#>  
#> free parameters:
#>          name matrix row col     Estimate   Std.Error A
#> 1    beta_1_1      A   1   1  0.669931175 0.018137570  
#> 2    beta_2_1      A   2   1  0.498049066 0.018526611  
#> 3    beta_3_1      A   3   1 -0.127742956 0.018258465  
#> 4    beta_1_2      A   1   2  0.023396648 0.014970530  
#> 5    beta_2_2      A   2   2  0.610487851 0.015291660  
#> 6    beta_3_2      A   3   2  0.446010259 0.015070313  
#> 7    beta_1_3      A   1   3 -0.008529650 0.015074977  
#> 8    beta_2_3      A   2   3 -0.016383915 0.015398350  
#> 9    beta_3_3      A   3   3  0.477810253 0.015175431  
#> 10  alpha_1_1      B   1   1 -0.009611010 0.007030785  
#> 11  alpha_2_1      B   2   1  0.006374320 0.007181592  
#> 12  alpha_3_1      B   3   1  0.011100096 0.007077638  
#> 13    psi_1_1      Q   1   1  0.097700098 0.003097301  
#> 14    psi_2_1      Q   2   1 -0.004983641 0.002239888  
#> 15    psi_3_1      Q   3   1 -0.002149173 0.002205244  
#> 16    psi_2_2      Q   2   2  0.101936329 0.003231599  
#> 17    psi_3_2      Q   3   2 -0.002091765 0.002252497  
#> 18    psi_3_3      Q   3   3  0.099006602 0.003138720  
#> 19    mu0_1_1    mu0   1   1 -0.126304458 0.151162127  
#> 20    mu0_2_1    mu0   2   1 -0.032853119 0.185647511  
#> 21    mu0_3_1    mu0   3   1  0.237104195 0.134593372  
#> 22 sigma0_1_1 sigma0   1   1  0.228489688 0.102184558  
#> 23 sigma0_2_1 sigma0   2   1  0.124679807 0.097108606  
#> 24 sigma0_3_1 sigma0   3   1  0.028010423 0.064942642  
#> 25 sigma0_2_2 sigma0   2   2  0.344667585 0.154143488  
#> 26 sigma0_3_2 sigma0   3   2  0.118594614 0.087466125  
#> 27 sigma0_3_3 sigma0   3   3  0.181145340 0.081011238  
#> 
#> Model Statistics: 
#>                |  Parameters  |  Degrees of Freedom  |  Fit (-2lnL units)
#>        Model:             27                   5973              3198.609
#>    Saturated:             NA                     NA                    NA
#> Independence:             NA                     NA                    NA
#> Number of observations/statistics: 2000/6000
#> 
#> Information Criteria: 
#>       |  df Penalty  |  Parameters Penalty  |  Sample-Size Adjusted
#> AIC:      -8747.391               3252.609                 3253.376
#> BIC:     -42201.581               3403.834                 3318.053
#> To get additional fit indices, see help(mxRefModels)
#> timestamp: 2026-11-30 03:56:10 
#> Wall clock time: 10.23336 secs 
#> optimizer:  SLSQP 
#> OpenMx version number: 2.23.1 
#> Need help?  See help(mxSummary)
```

## Population Values and Estimates

Each table below puts the population values used to simulate the data
next to the estimates of one method. Bias is the estimate minus the
population value. Because each model is fitted to a single simulated
data set, this is the error of one estimate, not a Monte Carlo bias,
which would average over many replications. The 95% confidence interval
is the Wald interval, \hat{\theta} \pm 1.96 \times \mathrm{SE}, unless
the caption says otherwise, and `Covers` shows whether it contains the
population value. The parameter names are the dynr names in every table.

\
`EstimatesTable`` ``<-`` ``function``(``population``, ``estimate``, ``se``, ``ll`` ``=`` ``NULL``, ``ul`` ``=`` ``NULL``)`` ``{`\
`  ``z`` ``<-`` ``stats``::`[`qnorm`](https://rdrr.io/r/stats/Normal.html)`(``p ``=`` ``0.975``)`\
`  ``if`` ``(`[`is.null`](https://rdrr.io/r/base/NULL.html)`(``ll``)``)`` ``{`\
`    ``ll`` ``<-`` ``estimate`` ``-`` ``z`` ``*`` ``se`\
`  ``}`\
`  ``if`` ``(`[`is.null`](https://rdrr.io/r/base/NULL.html)`(``ul``)``)`` ``{`\
`    ``ul`` ``<-`` ``estimate`` ``+`` ``z`` ``*`` ``se`\
`  ``}`\
`  `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(`\
`    Parameter ``=`` `[`names`](https://rdrr.io/r/base/names.html)`(``population``)``,`\
`    Population ``=`` `[`unname`](https://rdrr.io/r/base/unname.html)`(``population``)``,`\
`    Estimate ``=`` `[`unname`](https://rdrr.io/r/base/unname.html)`(``estimate``)``,`\
`    SE ``=`` `[`unname`](https://rdrr.io/r/base/unname.html)`(``se``)``,`\
`    Bias ``=`` `[`unname`](https://rdrr.io/r/base/unname.html)`(``estimate`` ``-`` ``population``)``,`\
``     `2.5%`  ```=`` `[`unname`](https://rdrr.io/r/base/unname.html)`(``ll``)``,`\
``     `97.5%`  ```=`` `[`unname`](https://rdrr.io/r/base/unname.html)`(``ul``)``,`\
`    Covers ``=`` `[`unname`](https://rdrr.io/r/base/unname.html)`(``population`` ``>=`` ``ll`` ``&`` ``population`` ``<=`` ``ul``)``,`\
`    check.names ``=`` ``FALSE`\
`  ``)`\
`}`

\
`# the population value for each dynr parameter name,`\
`# for example, "beta_1_2" is beta[1, 2] and "mu0_2_1" is mu0[2]`\
`population`` ``<-`` `[`vapply`](https://rdrr.io/r/base/lapply.html)`(`\
`  X ``=`` `[`strsplit`](https://rdrr.io/r/base/strsplit.html)`(``x ``=`` `[`names`](https://rdrr.io/r/base/names.html)`(`[`coef`](https://rdrr.io/r/stats/coef.html)`(``results``)``)``, split ``=`` ``"_"``)``,`\
`  FUN ``=`` ``function``(``x``)`` ``{`\
`    `[`as.matrix`](https://rdrr.io/r/base/matrix.html)`(`[`get`](https://rdrr.io/r/base/get.html)`(``x``[``1``]``)``)``[`[`as.integer`](https://rdrr.io/r/base/integer.html)`(``x``[``2``]``)``, `[`as.integer`](https://rdrr.io/r/base/integer.html)`(``x``[``3``]``)``]`\
`  ``}``,`\
`  FUN.VALUE ``=`` `[`numeric`](https://rdrr.io/r/base/numeric.html)`(``1``)`\
`)`\
[`names`](https://rdrr.io/r/base/names.html)`(``population``)`` ``<-`` `[`names`](https://rdrr.io/r/base/names.html)`(`[`coef`](https://rdrr.io/r/stats/coef.html)`(``results``)``)`

### dynr

\
`dynr_est`` ``<-`` `[`coef`](https://rdrr.io/r/stats/coef.html)`(``results``)`\
`dynr_se`` ``<-`` `[`sqrt`](https://rdrr.io/r/base/MathFun.html)`(`[`diag`](https://rdrr.io/r/base/diag.html)`(`[`vcov`](https://rdrr.io/r/stats/vcov.html)`(``results``)``)``)`\
`knitr``::`[`kable`](https://rdrr.io/pkg/knitr/man/kable.html)`(`\
`  x ``=`` ``EstimatesTable``(`\
`    population ``=`` ``population``,`\
`    estimate ``=`` ``dynr_est``[`[`names`](https://rdrr.io/r/base/names.html)`(``population``)``]``,`\
`    se ``=`` ``dynr_se``[`[`names`](https://rdrr.io/r/base/names.html)`(``population``)``]`\
`  ``)``,`\
`  digits ``=`` ``3``,`\
`  caption ``=`` ``"Population values and dynr estimates (one simulated data set)"`\
`)`

| Parameter  | Population | Estimate |    SE |   Bias |   2.5% |  97.5% | Covers |
|:-----------|-----------:|---------:|------:|-------:|-------:|-------:|:-------|
| alpha_1_1  |      0.000 |   -0.010 | 0.007 | -0.010 | -0.023 |  0.004 | TRUE   |
| alpha_2_1  |      0.000 |    0.006 | 0.007 |  0.006 | -0.008 |  0.020 | TRUE   |
| alpha_3_1  |      0.000 |    0.011 | 0.007 |  0.011 | -0.003 |  0.025 | TRUE   |
| beta_1_1   |      0.700 |    0.670 | 0.018 | -0.030 |  0.634 |  0.705 | TRUE   |
| beta_1_2   |      0.000 |    0.023 | 0.015 |  0.023 | -0.006 |  0.053 | TRUE   |
| beta_1_3   |      0.000 |   -0.009 | 0.015 | -0.009 | -0.038 |  0.021 | TRUE   |
| beta_2_1   |      0.500 |    0.498 | 0.019 | -0.002 |  0.462 |  0.534 | TRUE   |
| beta_2_2   |      0.600 |    0.610 | 0.015 |  0.010 |  0.580 |  0.640 | TRUE   |
| beta_2_3   |      0.000 |   -0.016 | 0.015 | -0.016 | -0.047 |  0.014 | TRUE   |
| beta_3_1   |     -0.100 |   -0.128 | 0.018 | -0.028 | -0.164 | -0.092 | TRUE   |
| beta_3_2   |      0.400 |    0.446 | 0.015 |  0.046 |  0.416 |  0.476 | FALSE  |
| beta_3_3   |      0.500 |    0.478 | 0.015 | -0.022 |  0.448 |  0.508 | TRUE   |
| psi_1_1    |      0.100 |    0.098 | 0.003 | -0.002 |  0.092 |  0.104 | TRUE   |
| psi_2_1    |      0.000 |   -0.005 | 0.002 | -0.005 | -0.009 | -0.001 | FALSE  |
| psi_3_1    |      0.000 |   -0.002 | 0.002 | -0.002 | -0.006 |  0.002 | TRUE   |
| psi_2_2    |      0.100 |    0.102 | 0.003 |  0.002 |  0.096 |  0.108 | TRUE   |
| psi_3_2    |      0.000 |   -0.002 | 0.002 | -0.002 | -0.007 |  0.002 | TRUE   |
| psi_3_3    |      0.100 |    0.099 | 0.003 | -0.001 |  0.093 |  0.105 | TRUE   |
| mu0_1_1    |      0.000 |   -0.126 | 0.151 | -0.126 | -0.423 |  0.170 | TRUE   |
| mu0_2_1    |      0.000 |   -0.033 | 0.186 | -0.033 | -0.397 |  0.331 | TRUE   |
| mu0_3_1    |      0.000 |    0.237 | 0.135 |  0.237 | -0.027 |  0.501 | TRUE   |
| sigma0_1_1 |      0.196 |    0.228 | 0.102 |  0.032 |  0.028 |  0.429 | TRUE   |
| sigma0_2_1 |      0.118 |    0.125 | 0.097 |  0.006 | -0.066 |  0.315 | TRUE   |
| sigma0_3_1 |      0.030 |    0.028 | 0.065 | -0.002 | -0.099 |  0.155 | TRUE   |
| sigma0_2_2 |      0.344 |    0.345 | 0.154 |  0.001 |  0.043 |  0.647 | TRUE   |
| sigma0_3_2 |      0.138 |    0.119 | 0.087 | -0.020 | -0.053 |  0.290 | TRUE   |
| sigma0_3_3 |      0.266 |    0.181 | 0.081 | -0.085 |  0.022 |  0.340 | TRUE   |

Population values and dynr estimates (one simulated data set) {.table
style="width:99%;"}

### OpenMx: State Space Model

\
`mx_ssm_est`` ``<-`` ``OpenMx``::`[`omxGetParameters`](https://rdrr.io/pkg/OpenMx/man/omxGetParameters.html)`(``fit_mx_ssm``)`\
`mx_ssm_se`` ``<-`` ``fit_mx_ssm``$``output``$``standardErrors``[``, ``1``]`\
`knitr``::`[`kable`](https://rdrr.io/pkg/knitr/man/kable.html)`(`\
`  x ``=`` ``EstimatesTable``(`\
`    population ``=`` ``population``,`\
`    estimate ``=`` ``mx_ssm_est``[`[`names`](https://rdrr.io/r/base/names.html)`(``population``)``]``,`\
`    se ``=`` ``mx_ssm_se``[`[`names`](https://rdrr.io/r/base/names.html)`(``population``)``]`\
`  ``)``,`\
`  digits ``=`` ``3``,`\
`  caption ``=`` `[`paste`](https://rdrr.io/r/base/paste.html)`(`\
`    ``"Population values and OpenMx state space estimates"``,`\
`    ``"(one simulated data set)"`\
`  ``)`\
`)`

| Parameter  | Population | Estimate |    SE |   Bias |   2.5% |  97.5% | Covers |
|:-----------|-----------:|---------:|------:|-------:|-------:|-------:|:-------|
| alpha_1_1  |      0.000 |   -0.010 | 0.007 | -0.010 | -0.023 |  0.004 | TRUE   |
| alpha_2_1  |      0.000 |    0.006 | 0.007 |  0.006 | -0.008 |  0.020 | TRUE   |
| alpha_3_1  |      0.000 |    0.011 | 0.007 |  0.011 | -0.003 |  0.025 | TRUE   |
| beta_1_1   |      0.700 |    0.670 | 0.018 | -0.030 |  0.634 |  0.705 | TRUE   |
| beta_1_2   |      0.000 |    0.023 | 0.015 |  0.023 | -0.006 |  0.053 | TRUE   |
| beta_1_3   |      0.000 |   -0.009 | 0.015 | -0.009 | -0.038 |  0.021 | TRUE   |
| beta_2_1   |      0.500 |    0.498 | 0.019 | -0.002 |  0.462 |  0.534 | TRUE   |
| beta_2_2   |      0.600 |    0.610 | 0.015 |  0.010 |  0.581 |  0.640 | TRUE   |
| beta_2_3   |      0.000 |   -0.016 | 0.015 | -0.016 | -0.047 |  0.014 | TRUE   |
| beta_3_1   |     -0.100 |   -0.128 | 0.018 | -0.028 | -0.164 | -0.092 | TRUE   |
| beta_3_2   |      0.400 |    0.446 | 0.015 |  0.046 |  0.416 |  0.476 | FALSE  |
| beta_3_3   |      0.500 |    0.478 | 0.015 | -0.022 |  0.448 |  0.508 | TRUE   |
| psi_1_1    |      0.100 |    0.098 | 0.003 | -0.002 |  0.092 |  0.104 | TRUE   |
| psi_2_1    |      0.000 |   -0.005 | 0.002 | -0.005 | -0.009 | -0.001 | FALSE  |
| psi_3_1    |      0.000 |   -0.002 | 0.002 | -0.002 | -0.006 |  0.002 | TRUE   |
| psi_2_2    |      0.100 |    0.102 | 0.003 |  0.002 |  0.096 |  0.108 | TRUE   |
| psi_3_2    |      0.000 |   -0.002 | 0.002 | -0.002 | -0.007 |  0.002 | TRUE   |
| psi_3_3    |      0.100 |    0.099 | 0.003 | -0.001 |  0.093 |  0.105 | TRUE   |
| mu0_1_1    |      0.000 |   -0.126 | 0.151 | -0.126 | -0.423 |  0.170 | TRUE   |
| mu0_2_1    |      0.000 |   -0.033 | 0.186 | -0.033 | -0.397 |  0.331 | TRUE   |
| mu0_3_1    |      0.000 |    0.237 | 0.135 |  0.237 | -0.027 |  0.501 | TRUE   |
| sigma0_1_1 |      0.196 |    0.228 | 0.102 |  0.032 |  0.028 |  0.429 | TRUE   |
| sigma0_2_1 |      0.118 |    0.125 | 0.097 |  0.006 | -0.066 |  0.315 | TRUE   |
| sigma0_3_1 |      0.030 |    0.028 | 0.065 | -0.002 | -0.099 |  0.155 | TRUE   |
| sigma0_2_2 |      0.344 |    0.345 | 0.154 |  0.001 |  0.043 |  0.647 | TRUE   |
| sigma0_3_2 |      0.138 |    0.119 | 0.087 | -0.020 | -0.053 |  0.290 | TRUE   |
| sigma0_3_3 |      0.266 |    0.181 | 0.081 | -0.085 |  0.022 |  0.340 | TRUE   |

Population values and OpenMx state space estimates (one simulated data
set) {.table style="width:99%;"}

### All Methods

The estimates of every method side by side. The methods maximize the
same likelihood, so their estimates should agree closely.

\
`knitr``::`[`kable`](https://rdrr.io/pkg/knitr/man/kable.html)`(`\
`  x ``=`` `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(`\
`    Parameter ``=`` `[`names`](https://rdrr.io/r/base/names.html)`(``population``)``,`\
`    Population ``=`` `[`unname`](https://rdrr.io/r/base/unname.html)`(``population``)``,`\
``     `dynr`  ```=`` `[`unname`](https://rdrr.io/r/base/unname.html)`(``dynr_est``[`[`names`](https://rdrr.io/r/base/names.html)`(``population``)``]``)``,`\
``     `OpenMx (SSM)`  ```=`` `[`unname`](https://rdrr.io/r/base/unname.html)`(``mx_ssm_est``[`[`names`](https://rdrr.io/r/base/names.html)`(``population``)``]``)``,`\
`    check.names ``=`` ``FALSE`\
`  ``)``,`\
`  digits ``=`` ``3``,`\
`  caption ``=`` ``"Population values and the estimates of every method"`\
`)`

| Parameter  | Population |   dynr | OpenMx (SSM) |
|:-----------|-----------:|-------:|-------------:|
| alpha_1_1  |      0.000 | -0.010 |       -0.010 |
| alpha_2_1  |      0.000 |  0.006 |        0.006 |
| alpha_3_1  |      0.000 |  0.011 |        0.011 |
| beta_1_1   |      0.700 |  0.670 |        0.670 |
| beta_1_2   |      0.000 |  0.023 |        0.023 |
| beta_1_3   |      0.000 | -0.009 |       -0.009 |
| beta_2_1   |      0.500 |  0.498 |        0.498 |
| beta_2_2   |      0.600 |  0.610 |        0.610 |
| beta_2_3   |      0.000 | -0.016 |       -0.016 |
| beta_3_1   |     -0.100 | -0.128 |       -0.128 |
| beta_3_2   |      0.400 |  0.446 |        0.446 |
| beta_3_3   |      0.500 |  0.478 |        0.478 |
| psi_1_1    |      0.100 |  0.098 |        0.098 |
| psi_2_1    |      0.000 | -0.005 |       -0.005 |
| psi_3_1    |      0.000 | -0.002 |       -0.002 |
| psi_2_2    |      0.100 |  0.102 |        0.102 |
| psi_3_2    |      0.000 | -0.002 |       -0.002 |
| psi_3_3    |      0.100 |  0.099 |        0.099 |
| mu0_1_1    |      0.000 | -0.126 |       -0.126 |
| mu0_2_1    |      0.000 | -0.033 |       -0.033 |
| mu0_3_1    |      0.000 |  0.237 |        0.237 |
| sigma0_1_1 |      0.196 |  0.228 |        0.228 |
| sigma0_2_1 |      0.118 |  0.125 |        0.125 |
| sigma0_3_1 |      0.030 |  0.028 |        0.028 |
| sigma0_2_2 |      0.344 |  0.345 |        0.345 |
| sigma0_3_2 |      0.138 |  0.119 |        0.119 |
| sigma0_3_3 |      0.266 |  0.181 |        0.181 |

Population values and the estimates of every method {.table}

## References

Chow, S.-M., Ho, M. R., Hamaker, E. L., & Dolan, C. V. (2010).
Equivalence and differences between structural equation modeling and
state-space modeling techniques. *Structural Equation Modeling: A
Multidisciplinary Journal*, *17*(2), 303–332.
<https://doi.org/10.1080/10705511003661553>

Hunter, M. D. (2018). State space modeling in an open source, modular,
structural equation modeling environment. *Structural Equation Modeling:
A Multidisciplinary Journal*, *25*(2), 307–324.
<https://doi.org/10.1080/10705511.2017.1369354>

Neale, M. C., Hunter, M. D., Pritikin, J. N., Zahery, M., Brick, T. R.,
Kirkpatrick, R. M., Estabrook, R., Bates, T. C., Maes, H. H., & Boker,
S. M. (2016). OpenMx 2.0: Extended structural equation and statistical
modeling. *Psychometrika*, *81*(2), 535–549.
<https://doi.org/10.1007/s11336-014-9435-8>

Ou, L., Hunter, M. D., & Chow, S.-M. (2019). What’s for dynr: A package
for linear and nonlinear dynamic modeling in R. *The R Journal*,
*11*(1), 91. <https://doi.org/10.32614/rj-2019-012>

Pesigan, I. J. A., Russell, M. A., & Chow, S.-M. (2025). Inferences and
effect sizes for direct, indirect, and total effects in continuous-time
mediation models. *Psychological Methods*.
<https://doi.org/10.1037/met0000779>

R Core Team. (2026). *R: A language and environment for statistical
computing*. R Foundation for Statistical Computing.
<https://www.R-project.org/>
