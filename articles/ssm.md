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

Let t = 100 be the number of time points and n = 25 be the number of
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
`#> [1] 25`\
`time`\
`#> [1] 100`\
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
`#>        id          time             y1                  y2           `\
`#>  Min.   : 1   Min.   : 0.00   Min.   :-2.315283   Min.   :-2.119634  `\
`#>  1st Qu.: 7   1st Qu.:24.75   1st Qu.:-0.423159   1st Qu.:-0.485144  `\
`#>  Median :13   Median :49.50   Median :-0.003778   Median : 0.033340  `\
`#>  Mean   :13   Mean   :49.50   Mean   :-0.004122   Mean   : 0.006145  `\
`#>  3rd Qu.:19   3rd Qu.:74.25   3rd Qu.: 0.415919   3rd Qu.: 0.502237  `\
`#>  Max.   :25   Max.   :99.00   Max.   : 2.209104   Max.   : 2.399015  `\
`#>        y3          `\
`#>  Min.   :-2.35791  `\
`#>  1st Qu.:-0.41188  `\
`#>  Median : 0.02036  `\
`#>  Mean   : 0.01667  `\
`#>  3rd Qu.: 0.44978  `\
`#>  Max.   : 2.07166`\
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
`#> Original fitted parameters:  -0.0008494499 0.005930845 0.004734663 0.6589828 `\
`#> 0.001146676 -0.001301584 0.4818841 0.5945372 -0.01143796 -0.06353698 0.4081337 `\
`#> 0.4328077 -2.208004 0.0120366 -0.1391925 -2.201227 -0.03016764 -2.104803 `\
`#> -1.659844 -1.649251 -1.810896 -0.1030143 -0.2337144 0.1526279 -2.438412 `\
`#> 0.583518 0.3874466 -1.162069 0.09859 -1.401592 `\
`#> `\
`#> Transformed fitted parameters:  -0.0008494499 0.005930845 0.004734663 0.6589828 `\
`#> 0.001146676 -0.001301584 0.4818841 0.5945372 -0.01143796 -0.06353698 0.4081337 `\
`#> 0.4328077 0.1099198 0.001323061 -0.01530002 0.1106832 -0.003522731 0.1241001 `\
`#> 0.1901686 0.1921937 0.1635076 -0.1030143 -0.2337144 0.1526279 0.08729941 `\
`#> 0.05094078 0.03382386 0.3425631 0.05057955 0.2623505 `\
`#> `\
`#> Doing end processing`\
`#> Successful trial`\
`#> Total Time: 32.05943 `\
`#> Backend Time: 31.59666`

#### Summary

The summary lists each estimate with its standard error, t value,
confidence interval, and p value.

\
[`summary`](https://rdrr.io/r/base/summary.html)`(``results``)`\
`#> Coefficients:`\
`#>              Estimate Std. Error t value   ci.lower   ci.upper`\
`#> alpha_1_1  -0.0008494  0.0073512  -0.116 -0.0152574  0.0135586`\
`#> alpha_2_1   0.0059308  0.0087196   0.680 -0.0111592  0.0230209`\
`#> alpha_3_1   0.0047347  0.0092357   0.513 -0.0133669  0.0228362`\
`#> beta_1_1    0.6589828  0.0653894  10.078  0.5308220  0.7871436`\
`#> beta_1_2    0.0011467  0.0379475   0.030 -0.0732290  0.0755223`\
`#> beta_1_3   -0.0013016  0.0289714  -0.045 -0.0580844  0.0554812`\
`#> beta_2_1    0.4818841  0.0649766   7.416  0.3545322  0.6092360`\
`#> beta_2_2    0.5945372  0.0479106  12.409  0.5006340  0.6884403`\
`#> beta_2_3   -0.0114380  0.0333322  -0.343 -0.0767679  0.0538920`\
`#> beta_3_1   -0.0635370  0.0501299  -1.267 -0.1617898  0.0347159`\
`#> beta_3_2    0.4081337  0.0522622   7.809  0.3057016  0.5105659`\
`#> beta_3_3    0.4328077  0.0547522   7.905  0.3254954  0.5401200`\
`#> psi_1_1     0.1099198  0.0222617   4.938  0.0662877  0.1535519`\
`#> psi_2_1     0.0013231  0.0071000   0.186 -0.0125926  0.0152387`\
`#> psi_3_1    -0.0153000  0.0067788  -2.257 -0.0285862 -0.0020139`\
`#> psi_2_2     0.1106832  0.0174336   6.349  0.0765139  0.1448525`\
`#> psi_3_2    -0.0035227  0.0067297  -0.523 -0.0167127  0.0096672`\
`#> psi_3_3     0.1241001  0.0272609   4.552  0.0706697  0.1775305`\
`#> theta_1_1   0.1901686  0.0182019  10.448  0.1544936  0.2258437`\
`#> theta_2_2   0.1921937  0.0170834  11.250  0.1587110  0.2256765`\
`#> theta_3_3   0.1635076  0.0264328   6.186  0.1117003  0.2153148`\
`#> mu0_1_1    -0.1030143  0.0928326  -1.110 -0.2849629  0.0789343`\
`#> mu0_2_1    -0.2337144  0.1392122  -1.679 -0.5065654  0.0391366`\
`#> mu0_3_1     0.1526279  0.1284418   1.188 -0.0991135  0.4043693`\
`#> sigma0_1_1  0.0872994  0.0587042   1.487 -0.0277587  0.2023575`\
`#> sigma0_2_1  0.0509408  0.0621789   0.819 -0.0709276  0.1728092`\
`#> sigma0_3_1  0.0338239  0.0585418   0.578 -0.0809159  0.1485636`\
`#> sigma0_2_2  0.3425631  0.1398039   2.450  0.0685525  0.6165737`\
`#> sigma0_3_2  0.0505796  0.0898831   0.563 -0.1255880  0.2267471`\
`#> sigma0_3_3  0.2623505  0.1177162   2.229  0.0316310  0.4930700`\
`#>                       Pr(>|t|)    `\
`#> alpha_1_1               0.4540    `\
`#> alpha_2_1               0.2482    `\
`#> alpha_3_1               0.3041    `\
`#> beta_1_1   <0.0000000000000002 ***`\
`#> beta_1_2                0.4879    `\
`#> beta_1_3                0.4821    `\
`#> beta_2_1   <0.0000000000000002 ***`\
`#> beta_2_2   <0.0000000000000002 ***`\
`#> beta_2_3                0.3658    `\
`#> beta_3_1                0.1026    `\
`#> beta_3_2   <0.0000000000000002 ***`\
`#> beta_3_3   <0.0000000000000002 ***`\
`#> psi_1_1    <0.0000000000000002 ***`\
`#> psi_2_1                 0.4261    `\
`#> psi_3_1                 0.0120 *  `\
`#> psi_2_2    <0.0000000000000002 ***`\
`#> psi_3_2                 0.3004    `\
`#> psi_3_3    <0.0000000000000002 ***`\
`#> theta_1_1  <0.0000000000000002 ***`\
`#> theta_2_2  <0.0000000000000002 ***`\
`#> theta_3_3  <0.0000000000000002 ***`\
`#> mu0_1_1                 0.1336    `\
`#> mu0_2_1                 0.0467 *  `\
`#> mu0_3_1                 0.1174    `\
`#> sigma0_1_1              0.0686 .  `\
`#> sigma0_2_1              0.2064    `\
`#> sigma0_3_1              0.2817    `\
`#> sigma0_2_2              0.0072 ** `\
`#> sigma0_3_2              0.2868    `\
`#> sigma0_3_3              0.0130 *  `\
`#> ---`\
`#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1`\
`#> `\
`#> -2 log-likelihood value at convergence = 13109.02`\
`#> AIC = 13169.02`\
`#> BIC = 13343.74`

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
Fit attempt 0, fit=13109.0174699058, new current best! (was 13138.0224545699)
                                                                             
#> 
#>  Solution found!  Final fit=13109.017 (started at 13138.022)  (1 attempt(s): 1 valid, 0 errors)
summary(fit_mx_ssm)
#> Summary of ssm 
#>  
#> free parameters:
#>          name matrix row col      Estimate   Std.Error A
#> 1    beta_1_1      A   1   1  0.6591749759 0.065549903  
#> 2    beta_2_1      A   2   1  0.4819752158 0.065056666  
#> 3    beta_3_1      A   3   1 -0.0635448317 0.050174667  
#> 4    beta_1_2      A   1   2  0.0010839665 0.038026236  
#> 5    beta_2_2      A   2   2  0.5945684797 0.047957862  
#> 6    beta_3_2      A   3   2  0.4081656526 0.052317859  
#> 7    beta_1_3      A   1   3 -0.0012405253 0.028997163  
#> 8    beta_2_3      A   2   3 -0.0114473182 0.033352906  
#> 9    beta_3_3      A   3   3  0.4328658872 0.054796892  
#> 10  alpha_1_1      B   1   1 -0.0008088055 0.007348691  
#> 11  alpha_2_1      B   2   1  0.0059638859 0.008719512  
#> 12  alpha_3_1      B   3   1  0.0047703655 0.009235290  
#> 13    psi_1_1      Q   1   1  0.1098558344 0.022303473  
#> 14    psi_2_1      Q   2   1  0.0013206532 0.007098898  
#> 15    psi_3_1      Q   3   1 -0.0152979139 0.006780654  
#> 16    psi_2_2      Q   2   2  0.1106480126 0.017451183  
#> 17    psi_3_2      Q   3   2 -0.0035187923 0.006729412  
#> 18    psi_3_3      Q   3   3  0.1240546824 0.027291709  
#> 19  theta_1_1      R   1   1  0.1902261547 0.018228060  
#> 20  theta_2_2      R   2   2  0.1922272317 0.017105679  
#> 21  theta_3_3      R   3   3  0.1635531025 0.026469341  
#> 22    mu0_1_1    mu0   1   1 -0.1029507852 0.092850248  
#> 23    mu0_2_1    mu0   2   1 -0.2336789615 0.139257036  
#> 24    mu0_3_1    mu0   3   1  0.1526820654 0.128458307  
#> 25 sigma0_1_1 sigma0   1   1  0.0872989576 0.059996696  
#> 26 sigma0_2_1 sigma0   2   1  0.0509527784 0.064655915  
#> 27 sigma0_3_1 sigma0   3   1  0.0338092137 0.059570531  
#> 28 sigma0_2_2 sigma0   2   2  0.3425085956 0.140398569  
#> 29 sigma0_3_2 sigma0   3   2  0.0505948764 0.090002531  
#> 30 sigma0_3_3 sigma0   3   3  0.2623221761 0.118151584  
#> 
#> Model Statistics: 
#>                |  Parameters  |  Degrees of Freedom  |  Fit (-2lnL units)
#>        Model:             30                   7470              13109.02
#>    Saturated:             NA                     NA                    NA
#> Independence:             NA                     NA                    NA
#> Number of observations/statistics: 2500/7500
#> 
#> Information Criteria: 
#>       |  df Penalty  |  Parameters Penalty  |  Sample-Size Adjusted
#> AIC:      -1830.983               13169.02                 13169.77
#> BIC:     -45336.606               13343.74                 13248.42
#> To get additional fit indices, see help(mxRefModels)
#> timestamp: 2026-12-14 03:45:53 
#> Wall clock time: 15.77802 secs 
#> optimizer:  SLSQP 
#> OpenMx version number: 2.23.3 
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
| alpha_1_1  |      0.000 |   -0.001 | 0.007 | -0.001 | -0.015 |  0.014 | TRUE   |
| alpha_2_1  |      0.000 |    0.006 | 0.009 |  0.006 | -0.011 |  0.023 | TRUE   |
| alpha_3_1  |      0.000 |    0.005 | 0.009 |  0.005 | -0.013 |  0.023 | TRUE   |
| beta_1_1   |      0.700 |    0.659 | 0.065 | -0.041 |  0.531 |  0.787 | TRUE   |
| beta_1_2   |      0.000 |    0.001 | 0.038 |  0.001 | -0.073 |  0.076 | TRUE   |
| beta_1_3   |      0.000 |   -0.001 | 0.029 | -0.001 | -0.058 |  0.055 | TRUE   |
| beta_2_1   |      0.500 |    0.482 | 0.065 | -0.018 |  0.355 |  0.609 | TRUE   |
| beta_2_2   |      0.600 |    0.595 | 0.048 | -0.005 |  0.501 |  0.688 | TRUE   |
| beta_2_3   |      0.000 |   -0.011 | 0.033 | -0.011 | -0.077 |  0.054 | TRUE   |
| beta_3_1   |     -0.100 |   -0.064 | 0.050 |  0.036 | -0.162 |  0.035 | TRUE   |
| beta_3_2   |      0.400 |    0.408 | 0.052 |  0.008 |  0.306 |  0.511 | TRUE   |
| beta_3_3   |      0.500 |    0.433 | 0.055 | -0.067 |  0.325 |  0.540 | TRUE   |
| psi_1_1    |      0.100 |    0.110 | 0.022 |  0.010 |  0.066 |  0.154 | TRUE   |
| psi_2_1    |      0.000 |    0.001 | 0.007 |  0.001 | -0.013 |  0.015 | TRUE   |
| psi_3_1    |      0.000 |   -0.015 | 0.007 | -0.015 | -0.029 | -0.002 | FALSE  |
| psi_2_2    |      0.100 |    0.111 | 0.017 |  0.011 |  0.077 |  0.145 | TRUE   |
| psi_3_2    |      0.000 |   -0.004 | 0.007 | -0.004 | -0.017 |  0.010 | TRUE   |
| psi_3_3    |      0.100 |    0.124 | 0.027 |  0.024 |  0.071 |  0.178 | TRUE   |
| theta_1_1  |      0.200 |    0.190 | 0.018 | -0.010 |  0.154 |  0.226 | TRUE   |
| theta_2_2  |      0.200 |    0.192 | 0.017 | -0.008 |  0.159 |  0.226 | TRUE   |
| theta_3_3  |      0.200 |    0.164 | 0.026 | -0.036 |  0.112 |  0.215 | TRUE   |
| mu0_1_1    |      0.000 |   -0.103 | 0.093 | -0.103 | -0.285 |  0.079 | TRUE   |
| mu0_2_1    |      0.000 |   -0.234 | 0.139 | -0.234 | -0.507 |  0.039 | TRUE   |
| mu0_3_1    |      0.000 |    0.153 | 0.128 |  0.153 | -0.099 |  0.404 | TRUE   |
| sigma0_1_1 |      0.196 |    0.087 | 0.059 | -0.109 | -0.028 |  0.202 | TRUE   |
| sigma0_2_1 |      0.118 |    0.051 | 0.062 | -0.067 | -0.071 |  0.173 | TRUE   |
| sigma0_3_1 |      0.030 |    0.034 | 0.059 |  0.004 | -0.081 |  0.149 | TRUE   |
| sigma0_2_2 |      0.344 |    0.343 | 0.140 | -0.001 |  0.069 |  0.617 | TRUE   |
| sigma0_3_2 |      0.138 |    0.051 | 0.090 | -0.088 | -0.126 |  0.227 | TRUE   |
| sigma0_3_3 |      0.266 |    0.262 | 0.118 | -0.004 |  0.032 |  0.493 | TRUE   |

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
| alpha_1_1  |      0.000 |   -0.001 | 0.007 | -0.001 | -0.015 |  0.014 | TRUE   |
| alpha_2_1  |      0.000 |    0.006 | 0.009 |  0.006 | -0.011 |  0.023 | TRUE   |
| alpha_3_1  |      0.000 |    0.005 | 0.009 |  0.005 | -0.013 |  0.023 | TRUE   |
| beta_1_1   |      0.700 |    0.659 | 0.066 | -0.041 |  0.531 |  0.788 | TRUE   |
| beta_1_2   |      0.000 |    0.001 | 0.038 |  0.001 | -0.073 |  0.076 | TRUE   |
| beta_1_3   |      0.000 |   -0.001 | 0.029 | -0.001 | -0.058 |  0.056 | TRUE   |
| beta_2_1   |      0.500 |    0.482 | 0.065 | -0.018 |  0.354 |  0.609 | TRUE   |
| beta_2_2   |      0.600 |    0.595 | 0.048 | -0.005 |  0.501 |  0.689 | TRUE   |
| beta_2_3   |      0.000 |   -0.011 | 0.033 | -0.011 | -0.077 |  0.054 | TRUE   |
| beta_3_1   |     -0.100 |   -0.064 | 0.050 |  0.036 | -0.162 |  0.035 | TRUE   |
| beta_3_2   |      0.400 |    0.408 | 0.052 |  0.008 |  0.306 |  0.511 | TRUE   |
| beta_3_3   |      0.500 |    0.433 | 0.055 | -0.067 |  0.325 |  0.540 | TRUE   |
| psi_1_1    |      0.100 |    0.110 | 0.022 |  0.010 |  0.066 |  0.154 | TRUE   |
| psi_2_1    |      0.000 |    0.001 | 0.007 |  0.001 | -0.013 |  0.015 | TRUE   |
| psi_3_1    |      0.000 |   -0.015 | 0.007 | -0.015 | -0.029 | -0.002 | FALSE  |
| psi_2_2    |      0.100 |    0.111 | 0.017 |  0.011 |  0.076 |  0.145 | TRUE   |
| psi_3_2    |      0.000 |   -0.004 | 0.007 | -0.004 | -0.017 |  0.010 | TRUE   |
| psi_3_3    |      0.100 |    0.124 | 0.027 |  0.024 |  0.071 |  0.178 | TRUE   |
| theta_1_1  |      0.200 |    0.190 | 0.018 | -0.010 |  0.154 |  0.226 | TRUE   |
| theta_2_2  |      0.200 |    0.192 | 0.017 | -0.008 |  0.159 |  0.226 | TRUE   |
| theta_3_3  |      0.200 |    0.164 | 0.026 | -0.036 |  0.112 |  0.215 | TRUE   |
| mu0_1_1    |      0.000 |   -0.103 | 0.093 | -0.103 | -0.285 |  0.079 | TRUE   |
| mu0_2_1    |      0.000 |   -0.234 | 0.139 | -0.234 | -0.507 |  0.039 | TRUE   |
| mu0_3_1    |      0.000 |    0.153 | 0.128 |  0.153 | -0.099 |  0.404 | TRUE   |
| sigma0_1_1 |      0.196 |    0.087 | 0.060 | -0.109 | -0.030 |  0.205 | TRUE   |
| sigma0_2_1 |      0.118 |    0.051 | 0.065 | -0.067 | -0.076 |  0.178 | TRUE   |
| sigma0_3_1 |      0.030 |    0.034 | 0.060 |  0.004 | -0.083 |  0.151 | TRUE   |
| sigma0_2_2 |      0.344 |    0.343 | 0.140 | -0.001 |  0.067 |  0.618 | TRUE   |
| sigma0_3_2 |      0.138 |    0.051 | 0.090 | -0.088 | -0.126 |  0.227 | TRUE   |
| sigma0_3_3 |      0.266 |    0.262 | 0.118 | -0.004 |  0.031 |  0.494 | TRUE   |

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
| alpha_1_1  |      0.000 | -0.001 |       -0.001 |
| alpha_2_1  |      0.000 |  0.006 |        0.006 |
| alpha_3_1  |      0.000 |  0.005 |        0.005 |
| beta_1_1   |      0.700 |  0.659 |        0.659 |
| beta_1_2   |      0.000 |  0.001 |        0.001 |
| beta_1_3   |      0.000 | -0.001 |       -0.001 |
| beta_2_1   |      0.500 |  0.482 |        0.482 |
| beta_2_2   |      0.600 |  0.595 |        0.595 |
| beta_2_3   |      0.000 | -0.011 |       -0.011 |
| beta_3_1   |     -0.100 | -0.064 |       -0.064 |
| beta_3_2   |      0.400 |  0.408 |        0.408 |
| beta_3_3   |      0.500 |  0.433 |        0.433 |
| psi_1_1    |      0.100 |  0.110 |        0.110 |
| psi_2_1    |      0.000 |  0.001 |        0.001 |
| psi_3_1    |      0.000 | -0.015 |       -0.015 |
| psi_2_2    |      0.100 |  0.111 |        0.111 |
| psi_3_2    |      0.000 | -0.004 |       -0.004 |
| psi_3_3    |      0.100 |  0.124 |        0.124 |
| theta_1_1  |      0.200 |  0.190 |        0.190 |
| theta_2_2  |      0.200 |  0.192 |        0.192 |
| theta_3_3  |      0.200 |  0.164 |        0.164 |
| mu0_1_1    |      0.000 | -0.103 |       -0.103 |
| mu0_2_1    |      0.000 | -0.234 |       -0.234 |
| mu0_3_1    |      0.000 |  0.153 |        0.153 |
| sigma0_1_1 |      0.196 |  0.087 |        0.087 |
| sigma0_2_1 |      0.118 |  0.051 |        0.051 |
| sigma0_3_1 |      0.030 |  0.034 |        0.034 |
| sigma0_2_2 |      0.344 |  0.343 |        0.343 |
| sigma0_3_2 |      0.138 |  0.051 |        0.051 |
| sigma0_3_3 |      0.266 |  0.262 |        0.262 |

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
