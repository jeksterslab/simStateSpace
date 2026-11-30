# The State Space Model

## Overview

A state space model describes variables that we cannot observe directly
(latent states) and how they change over time, using repeated,
error-prone measurements of them. It has two parts: a measurement model
that links the observed variables to the latent states, and a dynamic
model that describes how the latent states carry over and influence each
other from one occasion to the next.

This tutorial does three things:

1.  It writes a state space model with a first-order vector
    autoregressive dynamic model.
2.  It simulates data from the model with
    [`SimSSMFixed()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMFixed.md),
    with every individual sharing the same parameters.
3.  It fits the model to the simulated data with the `dynr` and `OpenMx`
    packages and compares both sets of estimates with the values used to
    simulate the data.

No prior knowledge of state space models is needed. If the model without
measurement error is enough for you, see the vignette on the vector
autoregressive model.

## Model

The measurement model is given by \boldsymbol{y}\_{i, t} =
\boldsymbol{\nu} + \boldsymbol{\Lambda} \boldsymbol{\eta}\_{i, t} +
\boldsymbol{\varepsilon}\_{i, t}, \quad \mathrm{with} \quad
\boldsymbol{\varepsilon}\_{i, t} \sim \mathcal{N} \left( \boldsymbol{0},
\boldsymbol{\Theta} \right) where \boldsymbol{y}\_{i, t},
\boldsymbol{\eta}\_{i, t}, and \boldsymbol{\varepsilon}\_{i, t} are
random variables and \boldsymbol{\nu}, \boldsymbol{\Lambda}, and
\boldsymbol{\Theta} are model parameters. \boldsymbol{y}\_{i, t}
represents a vector of observed random variables, \boldsymbol{\eta}\_{i,
t} a vector of latent random variables, and
\boldsymbol{\varepsilon}\_{i, t} a vector of random measurement errors,
at time t and individual i. \boldsymbol{\nu} denotes a vector of
intercepts, \boldsymbol{\Lambda} a matrix of factor loadings, and
\boldsymbol{\Theta} the covariance matrix of \boldsymbol{\varepsilon}.

In words, each observed variable is an intercept plus a weighted
combination of the latent variables plus measurement error. The latent
variables \boldsymbol{\eta}\_{i, t} are the quantities we care about
(for example, a person’s true stress level), and the observed variables
\boldsymbol{y}\_{i, t} are noisy measurements of them. Separating
measurement error from true change is the main reason to use a state
space model: measurement error affects only the occasion it occurs on,
while changes in the latent variables carry over in time.

An alternative representation of the measurement error is given by
\boldsymbol{\varepsilon}\_{i, t} = \boldsymbol{\Theta}^{\frac{1}{2}}
\boldsymbol{z}\_{i, t}, \quad \mathrm{with} \quad \boldsymbol{z}\_{i, t}
\sim \mathcal{N} \left( \boldsymbol{0}, \boldsymbol{I} \right) where
\boldsymbol{z}\_{i, t} is a vector of independent standard normal random
variables and \left( \boldsymbol{\Theta}^{\frac{1}{2}} \right) \left(
\boldsymbol{\Theta}^{\frac{1}{2}} \right)^{\prime} = \boldsymbol{\Theta}
.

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

In words, each latent variable at time t is a weighted sum of all the
latent variables at time t - 1, plus an intercept and a random shock.
The weights are the elements of \boldsymbol{\beta}:

- A diagonal element \beta\_{jj} is the autoregressive effect, how much
  of variable j carries over to the next occasion. Values closer to 1
  mean the variable changes slowly (high inertia).
- An off-diagonal element \beta\_{jk} is the cross-lagged effect of
  variable k at time t - 1 on variable j at time t. Note the order: the
  row is the outcome, the column is the predictor.

The shocks \boldsymbol{\zeta}\_{i, t} stand for everything that moves
the latent variables that the model does not explain. Unlike measurement
error, a shock carries over to later occasions through
\boldsymbol{\beta}. For the process to settle around a stable mean, all
eigenvalues of \boldsymbol{\beta} must have modulus less than 1.

An alternative representation of the dynamic noise is given by
\boldsymbol{\zeta}\_{i, t} = \boldsymbol{\Psi}^{\frac{1}{2}}
\boldsymbol{z}\_{i, t}, \quad \mathrm{with} \quad \boldsymbol{z}\_{i, t}
\sim \mathcal{N} \left( \boldsymbol{0}, \boldsymbol{I} \right) where
\left( \boldsymbol{\Psi}^{\frac{1}{2}} \right) \left(
\boldsymbol{\Psi}^{\frac{1}{2}} \right)^{\prime} = \boldsymbol{\Psi} .
This is how both kinds of noise are simulated: independent standard
normal draws are multiplied by a square root of the covariance matrix.
The functions in `simStateSpace` take this square root, the lower
triangular Cholesky factor, as the arguments `psi_l` (for
\boldsymbol{\Psi}) and `theta_l` (for \boldsymbol{\Theta}).

### Diagram

![State space diagram of the state space
model.](fig-vignettes-ssm-ssm.png)

State space diagram of the state space model.

The fitted model in state space form, for the first two occasions (t =
0, 1); later occasions repeat t = 1. Every parameter the model estimates
is drawn, including those that are zero in this example. Squares are
observed variables, circles are latent variables, and the triangle is
the constant 1. Each latent variable \eta\_{j, t} has one indicator
Y\_{j, t} with a loading of 1, and measurement error \varepsilon\_{j, t}
with variance \theta\_{jj}. The arrows between occasions are the
elements of \boldsymbol{\beta}: the horizontal arrows are the
autoregressive effects and the diagonal arrows the cross-lagged effects.
In this example, \eta\_{1} affects \eta\_{2} and \eta\_{3}, and
\eta\_{2} affects \eta\_{3}; \beta\_{12}, \beta\_{13}, and \beta\_{23}
are zero. \zeta\_{j, 1} is the process noise, with variances \psi\_{jj}
and covariances \psi\_{jk} (zero in this example). The arrows from the
triangle at t = 1 are the intercepts \alpha\_{j} (zero in this example).
A loop on a variable is its variance and a curved two-headed arrow a
covariance. At t = 0, the initial condition \boldsymbol{\eta}\_{0} \sim
\mathcal{N} \left( \boldsymbol{\mu}\_{0}, \boldsymbol{\Sigma}\_{0}
\right) gives the means \mu\_{\eta\_{j, 0}} (the arrows from the
triangle) and the variances \sigma\_{jj} and covariances \sigma\_{jk} of
the latent variables. In matrix form, all the latent variables at one
occasion form the state vector \boldsymbol{\eta}\_{t}, and all the
observed variables form \boldsymbol{y}\_{t}: \boldsymbol{\beta} carries
the state from one occasion to the next, \boldsymbol{\Lambda} maps the
state to the observed variables, \boldsymbol{\Psi} is the covariance
matrix of the process noise \boldsymbol{\zeta}\_{t}, and
\boldsymbol{\Theta} the covariance matrix of the measurement error
\boldsymbol{\varepsilon}\_{t}.
[`SimSSMFixed()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMFixed.md)
takes `beta`, `lambda`, `mu0`, and the Cholesky factors of
\boldsymbol{\Psi}, \boldsymbol{\Theta}, and \boldsymbol{\Sigma}\_{0}
(`psi_l`, `theta_l`, and `sigma0_l`).

## Data Generation

### Notation

Let t = 200 be the number of time points and n = 10 be the number of
individuals.

Let the measurement model intercept vector \boldsymbol{\nu} be given by

\boldsymbol{\nu} = \left( \begin{array}{c} 0 \\\\ 0 \\\\ 0 \\\\
\end{array} \right) .

Let the factor loadings matrix \boldsymbol{\Lambda} be given by

\boldsymbol{\Lambda} = \left( \begin{array}{ccc} 1 & 0 & 0 \\\\ 0 & 1 &
0 \\\\ 0 & 0 & 1 \\\\ \end{array} \right) .

Let the measurement error covariance matrix \boldsymbol{\Theta} be given
by

\boldsymbol{\Theta} = \left( \begin{array}{ccc} 0.2 & 0 & 0 \\\\ 0 & 0.2
& 0 \\\\ 0 & 0 & 0.2 \\\\ \end{array} \right) .

With \boldsymbol{\nu} = \boldsymbol{0} and \boldsymbol{\Lambda} =
\boldsymbol{I}, each observed variable measures one latent variable, and
\boldsymbol{\Theta} adds measurement error with variance 0.2 to each.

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
`#> [3,] 0.0000000 0.0000000 0.3162278`\
`nu`\
`#> [1] 0 0 0`\
`lambda`\
`#>      [,1] [,2] [,3]`\
`#> [1,]    1    0    0`\
`#> [2,]    0    1    0`\
`#> [3,]    0    0    1`\
`theta`\
`#>      [,1] [,2] [,3]`\
`#> [1,]  0.2  0.0  0.0`\
`#> [2,]  0.0  0.2  0.0`\
`#> [3,]  0.0  0.0  0.2`\
`theta_l`` ``# theta_l <- t(chol(theta))`\
`#>           [,1]      [,2]      [,3]`\
`#> [1,] 0.4472136 0.0000000 0.0000000`\
`#> [2,] 0.0000000 0.4472136 0.0000000`\
`#> [3,] 0.0000000 0.0000000 0.4472136`

### Visualizing the Dynamics Without Process Noise (n = 5 with Different Initial Condition)

To see what \boldsymbol{\beta} alone does, we first simulate five
individuals with the process noise and the measurement error set to
zero. Each individual starts at a different point, and the trajectories
return to the mean at a speed set by \boldsymbol{\beta}.

![](fig-vignettes-ssm-no-error-ssm-1.png)![](fig-vignettes-ssm-no-error-ssm-2.png)![](fig-vignettes-ssm-no-error-ssm-3.png)

### Using the `SimSSMFixed` Function from the `simStateSpace` Package to Simulate Data

Now we add the process noise and the measurement error and simulate the
full data set.
[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) returns
the data in long format, one row per individual and time point, with the
columns `id`, `time`, `y1`, `y2`, and `y3`.

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`simStateSpace`](https://github.com/jeksterslab/simStateSpace)`)`\
`sim`` ``<-`` `[`SimSSMFixed`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMFixed.md)`(`\
`  n ``=`` ``n``,`\
`  time ``=`` ``time``,`\
`  mu0 ``=`` ``mu0``,`\
`  sigma0_l ``=`` ``sigma0_l``,`\
`  alpha ``=`` ``alpha``,`\
`  beta ``=`` ``beta``,`\
`  psi_l ``=`` ``psi_l``,`\
`  nu ``=`` ``nu``,`\
`  lambda ``=`` ``lambda``,`\
`  theta_l ``=`` ``theta_l``,`\
`  type ``=`` ``0`\
`)`\
`data`` ``<-`` `[`as.data.frame`](https://rdrr.io/r/base/as.data.frame.html)`(``sim``)`\
[`head`](https://rdrr.io/r/utils/head.html)`(``data``)`\
`#>   id time          y1         y2         y3`\
`#> 1  1    0 -0.66908807 0.16178434  0.2955693`\
`#> 2  1    1 -0.23021811 0.22873073 -0.2540210`\
`#> 3  1    2  0.93689389 0.09496693 -0.9267506`\
`#> 4  1    3  0.04445794 0.67521289 -0.1792168`\
`#> 5  1    4  0.15413707 0.82591676  0.8976536`\
`#> 6  1    5 -0.09943698 0.67154173  0.2853507`\
[`summary`](https://rdrr.io/r/base/summary.html)`(``data``)`\
`#>        id            time              y1                  y2           `\
`#>  Min.   : 1.0   Min.   :  0.00   Min.   :-2.315283   Min.   :-2.092224  `\
`#>  1st Qu.: 3.0   1st Qu.: 49.75   1st Qu.:-0.419229   1st Qu.:-0.486763  `\
`#>  Median : 5.5   Median : 99.50   Median : 0.004236   Median : 0.034591  `\
`#>  Mean   : 5.5   Mean   : 99.50   Mean   :-0.002387   Mean   : 0.008276  `\
`#>  3rd Qu.: 8.0   3rd Qu.:149.25   3rd Qu.: 0.414362   3rd Qu.: 0.499517  `\
`#>  Max.   :10.0   Max.   :199.00   Max.   : 1.961879   Max.   : 2.398964  `\
`#>        y3          `\
`#>  Min.   :-2.34002  `\
`#>  1st Qu.:-0.41118  `\
`#>  Median : 0.02153  `\
`#>  Mean   : 0.02317  `\
`#>  3rd Qu.: 0.45024  `\
`#>  Max.   : 1.94049`\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``sim``)`

![](fig-vignettes-ssm-error-ssm-1.png)![](fig-vignettes-ssm-error-ssm-2.png)![](fig-vignettes-ssm-error-ssm-3.png)

## Model Fitting

The same simulated data are fitted with two programs that estimate state
space models by maximum likelihood with the Kalman filter: `dynr` and
`OpenMx`. The section Population Values and Estimates compares their
estimates with the population values.

### dynr

We fit the model with `dynr`, which estimates state space models by
maximum likelihood using the Kalman filter. The Kalman filter estimates
the latent states occasion by occasion, weighing the model’s prediction
against the new measurement.

A `dynr` model is built from pieces that match the equations above: the
data, the initial condition, the measurement model, the dynamic model,
and the noise. Each parameter gets a name (for example, `beta_2_1` for
\beta\_{21}), and the same name used in two places means one shared
parameter. The starting values are set to the population values for
convenience; with real data, they would be rough guesses.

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

The loadings \boldsymbol{\Lambda} are an identity matrix with no free
parameters (`"fixed"`).

\
`dynr_measurement`` ``<-`` ``dynr``::`[`prep.measurement`](https://rdrr.io/pkg/dynr/man/prep.measurement.html)`(`\
`  values.load ``=`` `[`diag`](https://rdrr.io/r/base/diag.html)`(``3``)``,`\
`  params.load ``=`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(``data ``=`` ``"fixed"``, nrow ``=`` ``3``, ncol ``=`` ``3``)``,`\
`  state.names ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"eta_1"``, ``"eta_2"``, ``"eta_3"``)``,`\
`  obs.names ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"y1"``, ``"y2"``, ``"y3"``)`\
`)`

#### Prepare Dynamic Process

Each formula is one row of the dynamic equation: the intercept
\alpha\_{j} plus the effects \beta\_{jk} of the three latent variables
at the previous occasion. `isContinuousTime = FALSE` makes this a
discrete-time model.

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

The process noise covariance \boldsymbol{\Psi} is estimated in full. The
measurement error covariance \boldsymbol{\Theta} is diagonal: the three
error variances are estimated, and the error covariances are fixed at
zero.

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
`  values.observed ``=`` ``theta``,`\
`  params.observed ``=`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(`\
`    data ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(`\
`      ``"theta_1_1"``, ``"fixed"``, ``"fixed"``,`\
`      ``"fixed"``, ``"theta_2_2"``, ``"fixed"``,`\
`      ``"fixed"``, ``"fixed"``, ``"theta_3_3"`\
`    ``)``,`\
`    nrow ``=`` ``3`\
`  ``)`\
`)`

#### Prepare the Model

The pieces are put together into one model. `dynr` writes the model as C
code to `outfile` and compiles it.

\
`model`` ``<-`` ``dynr``::`[`dynr.model`](https://rdrr.io/pkg/dynr/man/dynr.model.html)`(`\
`  data ``=`` ``dynr_data``,`\
`  initial ``=`` ``dynr_initial``,`\
`  measurement ``=`` ``dynr_measurement``,`\
`  dynamics ``=`` ``dynr_dynamics``,`\
`  noise ``=`` ``dynr_noise``,`\
`  outfile ``=`` ``"ssm.c"`\
`)`

The plot below shows the model equations with the parameter names.

![](fig-vignettes-ssm-model-ssm-1.png)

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
`#> Original fitted parameters:  0.0005368551 0.008235204 0.01013316 0.6868813 `\
`#> 0.001730163 0.002913754 0.4675764 0.5965132 -0.02147487 -0.05326514 0.392605 `\
`#> 0.4365367 -2.256573 0.02711671 -0.1489293 -2.151777 0.006419125 -2.127149 `\
`#> -1.660823 -1.662211 -1.8253 -0.1725023 -0.5161966 -0.02439533 -3.778195 `\
`#> 0.2891851 -0.0720055 -1.639686 -0.8167292 -4.24731 `\
`#> `\
`#> Transformed fitted parameters:  0.0005368551 0.008235204 0.01013316 0.6868813 `\
`#> 0.001730163 0.002913754 0.4675764 0.5965132 -0.02147487 -0.05326514 0.392605 `\
`#> 0.4365367 0.1047087 0.002839356 -0.0155942 0.1163543 0.0003235351 0.1215038 `\
`#> 0.1899826 0.1897191 0.1611693 -0.1725023 -0.5161966 -0.02439533 0.02286392 `\
`#> 0.006611905 -0.001646328 0.195953 -0.158955 0.1438555 `\
`#> `\
`#> Doing end processing`\
`#> Successful trial`\
`#> Total Time: 26.74525 `\
`#> Backend Time: 26.32156`

#### Summary

The summary lists each estimate with its standard error, t value,
confidence interval, and p value.

\
[`summary`](https://rdrr.io/r/base/summary.html)`(``results``)`\
`#> Coefficients:`\
`#>              Estimate Std. Error t value   ci.lower   ci.upper`\
`#> alpha_1_1   0.0005369  0.0079153   0.068 -0.0149769  0.0160506`\
`#> alpha_2_1   0.0082352  0.0097798   0.842 -0.0109328  0.0274033`\
`#> alpha_3_1   0.0101332  0.0101398   0.999 -0.0097405  0.0300068`\
`#> beta_1_1    0.6868813  0.0707087   9.714  0.5482949  0.8254677`\
`#> beta_1_2    0.0017302  0.0442332   0.039 -0.0849654  0.0884257`\
`#> beta_1_3    0.0029138  0.0324422   0.090 -0.0606717  0.0664992`\
`#> beta_2_1    0.4675764  0.0660541   7.079  0.3381127  0.5970401`\
`#> beta_2_2    0.5965132  0.0515128  11.580  0.4955499  0.6974765`\
`#> beta_2_3   -0.0214749  0.0371698  -0.578 -0.0943263  0.0513765`\
`#> beta_3_1   -0.0532651  0.0547354  -0.973 -0.1605446  0.0540143`\
`#> beta_3_2    0.3926050  0.0581564   6.751  0.2786206  0.5065894`\
`#> beta_3_3    0.4365367  0.0605189   7.213  0.3179219  0.5551515`\
`#> psi_1_1     0.1047087  0.0229263   4.567  0.0597740  0.1496435`\
`#> psi_2_1     0.0028394  0.0077728   0.365 -0.0123951  0.0180738`\
`#> psi_3_1    -0.0155942  0.0073852  -2.112 -0.0300689 -0.0011195`\
`#> psi_2_2     0.1163543  0.0203175   5.727  0.0765327  0.1561759`\
`#> psi_3_2     0.0003235  0.0074603   0.043 -0.0142984  0.0149455`\
`#> psi_3_3     0.1215038  0.0286697   4.238  0.0653123  0.1776953`\
`#> theta_1_1   0.1899826  0.0188981  10.053  0.1529430  0.2270221`\
`#> theta_2_2   0.1897191  0.0192855   9.837  0.1519202  0.2275180`\
`#> theta_3_3   0.1611693  0.0277768   5.802  0.1067277  0.2156108`\
`#> mu0_1_1    -0.1725023  0.1211401  -1.424 -0.4099325  0.0649279`\
`#> mu0_2_1    -0.5161966  0.1835774  -2.812 -0.8760018 -0.1563915`\
`#> mu0_3_1    -0.0243953  0.1712801  -0.142 -0.3600982  0.3113075`\
`#> sigma0_1_1  0.0228639  0.0612822   0.373 -0.0972471  0.1429749`\
`#> sigma0_2_1  0.0066119  0.0486178   0.136 -0.0886772  0.1019010`\
`#> sigma0_3_1 -0.0016463  0.0456133  -0.036 -0.0910467  0.0877540`\
`#> sigma0_2_2  0.1959530  0.1503385   1.303 -0.0987050  0.4906110`\
`#> sigma0_3_2 -0.1589550  0.1118975  -1.421 -0.3782700  0.0603601`\
`#> sigma0_3_3  0.1438555  0.1318769   1.091 -0.1146184  0.4023295`\
`#>                       Pr(>|t|)    `\
`#> alpha_1_1               0.4730    `\
`#> alpha_2_1               0.1999    `\
`#> alpha_3_1               0.1589    `\
`#> beta_1_1   <0.0000000000000002 ***`\
`#> beta_1_2                0.4844    `\
`#> beta_1_3                0.4642    `\
`#> beta_2_1   <0.0000000000000002 ***`\
`#> beta_2_2   <0.0000000000000002 ***`\
`#> beta_2_3                0.2817    `\
`#> beta_3_1                0.1653    `\
`#> beta_3_2   <0.0000000000000002 ***`\
`#> beta_3_3   <0.0000000000000002 ***`\
`#> psi_1_1    <0.0000000000000002 ***`\
`#> psi_2_1                 0.3575    `\
`#> psi_3_1                 0.0174 *  `\
`#> psi_2_2    <0.0000000000000002 ***`\
`#> psi_3_2                 0.4827    `\
`#> psi_3_3    <0.0000000000000002 ***`\
`#> theta_1_1  <0.0000000000000002 ***`\
`#> theta_2_2  <0.0000000000000002 ***`\
`#> theta_3_3  <0.0000000000000002 ***`\
`#> mu0_1_1                 0.0773 .  `\
`#> mu0_2_1                 0.0025 ** `\
`#> mu0_3_1                 0.4434    `\
`#> sigma0_1_1              0.3546    `\
`#> sigma0_2_1              0.4459    `\
`#> sigma0_3_1              0.4856    `\
`#> sigma0_2_2              0.0963 .  `\
`#> sigma0_3_2              0.0778 .  `\
`#> sigma0_3_3              0.1377    `\
`#> ---`\
`#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1`\
`#> `\
`#> -2 log-likelihood value at convergence = 10423.49`\
`#> AIC = 10483.49`\
`#> BIC = 10651.52`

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

The matrices of the model, with the dynr labels.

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
`labels_theta`` ``<-`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(`\
`  data ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(`\
`    ``"theta_1_1"``, ``NA``, ``NA``,`\
`    ``NA``, ``"theta_2_2"``, ``NA``,`\
`    ``NA``, ``NA``, ``"theta_3_3"`\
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
`  values ``=`` ``lambda``,`\
`  dimnames ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(``observed``, ``states``)``,`\
`  name ``=`` ``"C"`\
`)`\
`mx_d`` ``<-`` ``OpenMx``::`[`mxMatrix`](https://rdrr.io/pkg/OpenMx/man/mxMatrix.html)`(`\
`  type ``=`` ``"Full"``,`\
`  nrow ``=`` ``3``,`\
`  ncol ``=`` ``1``,`\
`  free ``=`` ``FALSE``,`\
`  values ``=`` ``nu``,`\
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
`  free ``=`` ``!`[`is.na`](https://rdrr.io/r/base/NA.html)`(``labels_theta``)``,`\
`  values ``=`` ``theta``,`\
`  labels ``=`` ``labels_theta``,`\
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
whose matrices are those of the parent model (`ssm.A`, and so on), and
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
  A = "ssm.A",
  B = "ssm.B",
  C = "ssm.C",
  D = "ssm.D",
  Q = "ssm.Q",
  R = "ssm.R",
  x0 = "ssm.x0",
  P0 = "ssm.P0",
  u = "ssm.u"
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
  name = "ssm",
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
Fit attempt 0, fit=10423.4910297175, new current best! (was 10460.2502671522)
                                                                             
#> 
#>  Solution found!  Final fit=10423.491 (started at 10460.25)  (1 attempt(s): 1 valid, 0 errors)
summary(fit_mx_ssm)
#> Summary of ssm 
#>  
#> free parameters:
#>          name matrix row col      Estimate   Std.Error A
#> 1    beta_1_1      A   1   1  0.6870527671 0.070856681  
#> 2    beta_2_1      A   2   1  0.4676112723 0.066099271  
#> 3    beta_3_1      A   3   1 -0.0533136080 0.054626277  
#> 4    beta_1_2      A   1   2  0.0016721657 0.044283227  
#> 5    beta_2_2      A   2   2  0.5965923311 0.051436401  
#> 6    beta_3_2      A   3   2  0.3926896964 0.057993332  
#> 7    beta_1_3      A   1   3  0.0029618584 0.032439179  
#> 8    beta_2_3      A   2   3 -0.0215078272 0.037145392  
#> 9    beta_3_3      A   3   3  0.4365401498 0.060330764  
#> 10  alpha_1_1      B   1   1  0.0005781622 0.007913018  
#> 11  alpha_2_1      B   2   1  0.0082697083 0.009778807  
#> 12  alpha_3_1      B   3   1  0.0101699098 0.010140504  
#> 13    psi_1_1      Q   1   1  0.1046546938 0.022985757  
#> 14    psi_2_1      Q   2   1  0.0028415508 0.007765456  
#> 15    psi_3_1      Q   3   1 -0.0155873832 0.007379970  
#> 16    psi_2_2      Q   2   2  0.1163024918 0.020243918  
#> 17    psi_3_2      Q   3   2  0.0003253779 0.007462244  
#> 18    psi_3_3      Q   3   3  0.1214805627 0.028580947  
#> 19  theta_1_1      R   1   1  0.1900319934 0.018954430  
#> 20  theta_2_2      R   2   2  0.1897683711 0.019224574  
#> 21  theta_3_3      R   3   3  0.1611923148 0.027708710  
#> 22    mu0_1_1    mu0   1   1 -0.1724568510 0.121169704  
#> 23    mu0_2_1    mu0   2   1 -0.5162093066 0.183983725  
#> 24    mu0_3_1    mu0   3   1 -0.0243650054 0.171498190  
#> 25 sigma0_1_1 sigma0   1   1  0.0228759409 0.064921016  
#> 26 sigma0_2_1 sigma0   2   1  0.0065770042 0.070568324  
#> 27 sigma0_3_1 sigma0   3   1 -0.0015911620 0.065220466  
#> 28 sigma0_2_2 sigma0   2   2  0.1959542308 0.151674055  
#> 29 sigma0_3_2 sigma0   3   2 -0.1589416576 0.112980144  
#> 30 sigma0_3_3 sigma0   3   3  0.1438519025 0.132843464  
#> 
#> Model Statistics: 
#>                |  Parameters  |  Degrees of Freedom  |  Fit (-2lnL units)
#>        Model:             30                   5970              10423.49
#>    Saturated:             NA                     NA                    NA
#> Independence:             NA                     NA                    NA
#> Number of observations/statistics: 2000/6000
#> 
#> Information Criteria: 
#>       |  df Penalty  |  Parameters Penalty  |  Sample-Size Adjusted
#> AIC:      -1516.509               10483.49                 10484.44
#> BIC:     -34953.897               10651.52                 10556.21
#> To get additional fit indices, see help(mxRefModels)
#> timestamp: 2026-11-30 03:49:00 
#> Wall clock time: 12.52538 secs 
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
| alpha_1_1  |      0.000 |    0.001 | 0.008 |  0.001 | -0.015 |  0.016 | TRUE   |
| alpha_2_1  |      0.000 |    0.008 | 0.010 |  0.008 | -0.011 |  0.027 | TRUE   |
| alpha_3_1  |      0.000 |    0.010 | 0.010 |  0.010 | -0.010 |  0.030 | TRUE   |
| beta_1_1   |      0.700 |    0.687 | 0.071 | -0.013 |  0.548 |  0.825 | TRUE   |
| beta_1_2   |      0.000 |    0.002 | 0.044 |  0.002 | -0.085 |  0.088 | TRUE   |
| beta_1_3   |      0.000 |    0.003 | 0.032 |  0.003 | -0.061 |  0.066 | TRUE   |
| beta_2_1   |      0.500 |    0.468 | 0.066 | -0.032 |  0.338 |  0.597 | TRUE   |
| beta_2_2   |      0.600 |    0.597 | 0.052 | -0.003 |  0.496 |  0.697 | TRUE   |
| beta_2_3   |      0.000 |   -0.021 | 0.037 | -0.021 | -0.094 |  0.051 | TRUE   |
| beta_3_1   |     -0.100 |   -0.053 | 0.055 |  0.047 | -0.161 |  0.054 | TRUE   |
| beta_3_2   |      0.400 |    0.393 | 0.058 | -0.007 |  0.279 |  0.507 | TRUE   |
| beta_3_3   |      0.500 |    0.437 | 0.061 | -0.063 |  0.318 |  0.555 | TRUE   |
| psi_1_1    |      0.100 |    0.105 | 0.023 |  0.005 |  0.060 |  0.150 | TRUE   |
| psi_2_1    |      0.000 |    0.003 | 0.008 |  0.003 | -0.012 |  0.018 | TRUE   |
| psi_3_1    |      0.000 |   -0.016 | 0.007 | -0.016 | -0.030 | -0.001 | FALSE  |
| psi_2_2    |      0.100 |    0.116 | 0.020 |  0.016 |  0.077 |  0.156 | TRUE   |
| psi_3_2    |      0.000 |    0.000 | 0.007 |  0.000 | -0.014 |  0.015 | TRUE   |
| psi_3_3    |      0.100 |    0.122 | 0.029 |  0.022 |  0.065 |  0.178 | TRUE   |
| theta_1_1  |      0.200 |    0.190 | 0.019 | -0.010 |  0.153 |  0.227 | TRUE   |
| theta_2_2  |      0.200 |    0.190 | 0.019 | -0.010 |  0.152 |  0.228 | TRUE   |
| theta_3_3  |      0.200 |    0.161 | 0.028 | -0.039 |  0.107 |  0.216 | TRUE   |
| mu0_1_1    |      0.000 |   -0.173 | 0.121 | -0.173 | -0.410 |  0.065 | TRUE   |
| mu0_2_1    |      0.000 |   -0.516 | 0.184 | -0.516 | -0.876 | -0.156 | FALSE  |
| mu0_3_1    |      0.000 |   -0.024 | 0.171 | -0.024 | -0.360 |  0.311 | TRUE   |
| sigma0_1_1 |      0.196 |    0.023 | 0.061 | -0.173 | -0.097 |  0.143 | FALSE  |
| sigma0_2_1 |      0.118 |    0.007 | 0.049 | -0.112 | -0.089 |  0.102 | FALSE  |
| sigma0_3_1 |      0.030 |   -0.002 | 0.046 | -0.032 | -0.091 |  0.088 | TRUE   |
| sigma0_2_2 |      0.344 |    0.196 | 0.150 | -0.148 | -0.099 |  0.491 | TRUE   |
| sigma0_3_2 |      0.138 |   -0.159 | 0.112 | -0.297 | -0.378 |  0.060 | FALSE  |
| sigma0_3_3 |      0.266 |    0.144 | 0.132 | -0.123 | -0.115 |  0.402 | TRUE   |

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
| alpha_1_1  |      0.000 |    0.001 | 0.008 |  0.001 | -0.015 |  0.016 | TRUE   |
| alpha_2_1  |      0.000 |    0.008 | 0.010 |  0.008 | -0.011 |  0.027 | TRUE   |
| alpha_3_1  |      0.000 |    0.010 | 0.010 |  0.010 | -0.010 |  0.030 | TRUE   |
| beta_1_1   |      0.700 |    0.687 | 0.071 | -0.013 |  0.548 |  0.826 | TRUE   |
| beta_1_2   |      0.000 |    0.002 | 0.044 |  0.002 | -0.085 |  0.088 | TRUE   |
| beta_1_3   |      0.000 |    0.003 | 0.032 |  0.003 | -0.061 |  0.067 | TRUE   |
| beta_2_1   |      0.500 |    0.468 | 0.066 | -0.032 |  0.338 |  0.597 | TRUE   |
| beta_2_2   |      0.600 |    0.597 | 0.051 | -0.003 |  0.496 |  0.697 | TRUE   |
| beta_2_3   |      0.000 |   -0.022 | 0.037 | -0.022 | -0.094 |  0.051 | TRUE   |
| beta_3_1   |     -0.100 |   -0.053 | 0.055 |  0.047 | -0.160 |  0.054 | TRUE   |
| beta_3_2   |      0.400 |    0.393 | 0.058 | -0.007 |  0.279 |  0.506 | TRUE   |
| beta_3_3   |      0.500 |    0.437 | 0.060 | -0.063 |  0.318 |  0.555 | TRUE   |
| psi_1_1    |      0.100 |    0.105 | 0.023 |  0.005 |  0.060 |  0.150 | TRUE   |
| psi_2_1    |      0.000 |    0.003 | 0.008 |  0.003 | -0.012 |  0.018 | TRUE   |
| psi_3_1    |      0.000 |   -0.016 | 0.007 | -0.016 | -0.030 | -0.001 | FALSE  |
| psi_2_2    |      0.100 |    0.116 | 0.020 |  0.016 |  0.077 |  0.156 | TRUE   |
| psi_3_2    |      0.000 |    0.000 | 0.007 |  0.000 | -0.014 |  0.015 | TRUE   |
| psi_3_3    |      0.100 |    0.121 | 0.029 |  0.021 |  0.065 |  0.177 | TRUE   |
| theta_1_1  |      0.200 |    0.190 | 0.019 | -0.010 |  0.153 |  0.227 | TRUE   |
| theta_2_2  |      0.200 |    0.190 | 0.019 | -0.010 |  0.152 |  0.227 | TRUE   |
| theta_3_3  |      0.200 |    0.161 | 0.028 | -0.039 |  0.107 |  0.216 | TRUE   |
| mu0_1_1    |      0.000 |   -0.172 | 0.121 | -0.172 | -0.410 |  0.065 | TRUE   |
| mu0_2_1    |      0.000 |   -0.516 | 0.184 | -0.516 | -0.877 | -0.156 | FALSE  |
| mu0_3_1    |      0.000 |   -0.024 | 0.171 | -0.024 | -0.360 |  0.312 | TRUE   |
| sigma0_1_1 |      0.196 |    0.023 | 0.065 | -0.173 | -0.104 |  0.150 | FALSE  |
| sigma0_2_1 |      0.118 |    0.007 | 0.071 | -0.112 | -0.132 |  0.145 | TRUE   |
| sigma0_3_1 |      0.030 |   -0.002 | 0.065 | -0.031 | -0.129 |  0.126 | TRUE   |
| sigma0_2_2 |      0.344 |    0.196 | 0.152 | -0.148 | -0.101 |  0.493 | TRUE   |
| sigma0_3_2 |      0.138 |   -0.159 | 0.113 | -0.297 | -0.380 |  0.062 | FALSE  |
| sigma0_3_3 |      0.266 |    0.144 | 0.133 | -0.123 | -0.117 |  0.404 | TRUE   |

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
| alpha_1_1  |      0.000 |  0.001 |        0.001 |
| alpha_2_1  |      0.000 |  0.008 |        0.008 |
| alpha_3_1  |      0.000 |  0.010 |        0.010 |
| beta_1_1   |      0.700 |  0.687 |        0.687 |
| beta_1_2   |      0.000 |  0.002 |        0.002 |
| beta_1_3   |      0.000 |  0.003 |        0.003 |
| beta_2_1   |      0.500 |  0.468 |        0.468 |
| beta_2_2   |      0.600 |  0.597 |        0.597 |
| beta_2_3   |      0.000 | -0.021 |       -0.022 |
| beta_3_1   |     -0.100 | -0.053 |       -0.053 |
| beta_3_2   |      0.400 |  0.393 |        0.393 |
| beta_3_3   |      0.500 |  0.437 |        0.437 |
| psi_1_1    |      0.100 |  0.105 |        0.105 |
| psi_2_1    |      0.000 |  0.003 |        0.003 |
| psi_3_1    |      0.000 | -0.016 |       -0.016 |
| psi_2_2    |      0.100 |  0.116 |        0.116 |
| psi_3_2    |      0.000 |  0.000 |        0.000 |
| psi_3_3    |      0.100 |  0.122 |        0.121 |
| theta_1_1  |      0.200 |  0.190 |        0.190 |
| theta_2_2  |      0.200 |  0.190 |        0.190 |
| theta_3_3  |      0.200 |  0.161 |        0.161 |
| mu0_1_1    |      0.000 | -0.173 |       -0.172 |
| mu0_2_1    |      0.000 | -0.516 |       -0.516 |
| mu0_3_1    |      0.000 | -0.024 |       -0.024 |
| sigma0_1_1 |      0.196 |  0.023 |        0.023 |
| sigma0_2_1 |      0.118 |  0.007 |        0.007 |
| sigma0_3_1 |      0.030 | -0.002 |       -0.002 |
| sigma0_2_2 |      0.344 |  0.196 |        0.196 |
| sigma0_3_2 |      0.138 | -0.159 |       -0.159 |
| sigma0_3_3 |      0.266 |  0.144 |        0.144 |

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
