# The Ornstein-Uhlenbeck Model

## Overview

The Ornstein-Uhlenbeck (OU) model is a continuous-time model for
variables that are pulled back toward an equilibrium level after they
are pushed away from it, for example, mood returning to a person’s usual
level after a stressful event. Continuous time means the model describes
change at every moment, not only at the occasions we measure, so the
same parameters apply whether measurements are one hour or one day
apart, and the spacing can differ between occasions.

The model is a state space model with two parts: a measurement model
that links the observed variables to the latent (unobserved) states, and
a dynamic model, here a stochastic differential equation, that describes
how the latent states change over time.

This tutorial does three things:

1.  It writes the multivariate OU model as a state space model.
2.  It simulates data from the model with
    [`SimSSMOUFixed()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMOUFixed.md),
    with every individual sharing the same parameters.
3.  It fits the model to the simulated data with the `dynr` and `OpenMx`
    packages and compares both sets of estimates with the values used to
    simulate the data.

No prior knowledge of state space models is needed. The vignettes on the
vector autoregressive model and the state space model cover the
discrete-time versions.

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

The dynamic structure is given by \mathrm{d} \boldsymbol{\eta}\_{i, t} =
\boldsymbol{\Phi} \left( \boldsymbol{\eta}\_{i, t} - \boldsymbol{\mu}
\right) \mathrm{d}t + \boldsymbol{\Sigma}^{\frac{1}{2}} \mathrm{d}
\boldsymbol{W}\_{i, t} where \boldsymbol{\mu} is the long-term mean or
equilibrium level, \boldsymbol{\Phi} is the rate of mean reversion,
determining how quickly the variable returns to its mean,
\boldsymbol{\Sigma} is the matrix of volatility or randomness in the
process, and \mathrm{d}\boldsymbol{W} is a Wiener process or Brownian
motion, which represents random fluctuations.

In words, \mathrm{d} \boldsymbol{\eta}\_{i, t} is the change in the
latent variables over a very short time \mathrm{d}t. The change has two
parts: a pull toward the equilibrium \boldsymbol{\mu}, proportional to
the distance \boldsymbol{\eta}\_{i, t} - \boldsymbol{\mu}, and random
fluctuations with covariance \boldsymbol{\Sigma} per unit time.

- With this sign convention, a diagonal element \phi\_{jj} is negative
  for a variable that returns to its equilibrium. The more negative it
  is, the faster the return.
- An off-diagonal element \phi\_{jk} is the effect of the distance of
  variable k from its equilibrium on the rate of change of variable j.
  As in the discrete-time models, the row is the outcome and the column
  is the predictor.

For the process to settle around \boldsymbol{\mu}, all eigenvalues of
\boldsymbol{\Phi} must have negative real parts.

Over a time interval \Delta t, the OU model implies a discrete-time
vector autoregressive model with transition matrix \boldsymbol{\beta} =
\exp \left( \boldsymbol{\Phi} \Delta t \right), the matrix exponential.
[`SimSSMOUFixed()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMOUFixed.md)
uses this exact discretization to simulate the data, so no approximation
error is introduced.

### Diagram

![State space diagram of the OU model.](fig-vignettes-ou-ssm.png)

State space diagram of the OU model.

The fitted model in state space form, at the first two occasions of
measurement, \Delta t apart (labelled t = 0 and t = 1); later occasions
repeat the second. Every parameter the model estimates is drawn,
including those that are zero in this example. Squares are observed
variables, circles are latent variables, and the triangle is the
constant 1. Each latent variable \eta\_{j, t} has one indicator Y\_{j,
t} with a loading of 1, and measurement error \varepsilon\_{j, t} with
variance \theta\_{jj}. The model estimates \boldsymbol{\Phi},
\boldsymbol{\mu}, and \boldsymbol{\Sigma}; between occasions they enter
as \boldsymbol{\beta} = \exp \left( \boldsymbol{\Phi} \Delta t \right)
(the arrows between occasions), \boldsymbol{\alpha} = \left(
\boldsymbol{I} - \boldsymbol{\beta} \right) \boldsymbol{\mu} (the arrows
from the triangle at the second occasion), and \boldsymbol{\Psi}, the
covariance matrix of the process noise \zeta\_{j, 1} (the note under the
diagram). Because \boldsymbol{\Phi} is lower triangular in this example,
so is \boldsymbol{\beta}: \eta\_{1} affects \eta\_{2} and \eta\_{3}, and
\eta\_{2} affects \eta\_{3}; \boldsymbol{\Psi} is full. A loop on a
variable is its variance and a curved two-headed arrow a covariance. At
t = 0, the initial condition \boldsymbol{\eta}\_{0} \sim \mathcal{N}
\left( \boldsymbol{\mu}\_{0}, \boldsymbol{\Sigma}\_{0} \right) gives the
means \mu\_{\eta\_{j, 0}} (the arrows from the triangle) and the
variances \sigma\_{jj} and covariances \sigma\_{jk} of the latent
variables. \boldsymbol{\Lambda} maps the state to the observed
variables, and \boldsymbol{\Theta} is the covariance matrix of the
measurement error.
[`SimSSMOUFixed()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMOUFixed.md)
takes `phi`, `lambda`, `delta_t`, `mu0`, and the Cholesky factors of
\boldsymbol{\Sigma}, \boldsymbol{\Theta}, and \boldsymbol{\Sigma}\_{0}
(`sigma_l`, `theta_l`, and `sigma0_l`), and does the discretization
itself.

## Data Generation

### Notation

Let t = 1000 be the number of time points and n = 10 be the number of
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

\boldsymbol{\Sigma}\_{0} = \left( \begin{array}{ccc} 0.3425148 &
0.3296023 & 0.0343817 \\\\ 0.3296023 & 0.5664625 & 0.2545955 \\\\
0.0343817 & 0.2545955 & 0.2999909 \\\\ \end{array} \right) .

Let the long-term mean vector \boldsymbol{\mu} be given by

\boldsymbol{\mu} = \left( \begin{array}{c} 0 \\\\ 0 \\\\ 0 \\\\
\end{array} \right) .

Let the rate of mean reversion matrix \boldsymbol{\Phi} be given by

\boldsymbol{\Phi} = \left( \begin{array}{ccc} -0.357 & 0 & 0 \\\\ 0.771
& -0.511 & 0 \\\\ -0.45 & 0.729 & -0.693 \\\\ \end{array} \right) .

Read the columns as predictors and the rows as outcomes. The diagonal
elements are all negative, so each variable returns to its equilibrium.
In addition, \eta\_{1} pushes up the change in \eta\_{2} (0.771),
\eta\_{2} pushes up the change in \eta\_{3} (0.729), and \eta\_{1}
pushes down the change in \eta\_{3} (-0.45). Because \boldsymbol{\Phi}
is lower triangular, its eigenvalues are its diagonal elements, all
negative, so the process is stable.

Let the dynamic process noise covariance matrix \boldsymbol{\Sigma} be
given by

\boldsymbol{\Sigma} = \left( \begin{array}{ccc} 0.2445556 & 0.0220159 &
-0.0500476 \\\\ 0.0220159 & 0.070678 & 0.0153946 \\\\ -0.0500476 &
0.0153946 & 0.0755306 \\\\ \end{array} \right) .

Let \Delta t = 0.1.

The data are measured every 0.1 time units. For example, if the time
unit is one day, the 1000 occasions span 99.9 days.

The initial condition describes where each individual starts. Here, the
mean vector and covariance matrix of \boldsymbol{\eta}\_{0} are the
model-implied mean and covariance of the stable process, computed with
[`LinSDEMeanEta()`](https://jeksterslab.github.io/simStateSpace/reference/LinSDEMeanEta.md)
and
[`LinSDECovEta()`](https://jeksterslab.github.io/simStateSpace/reference/LinSDECovEta.md),
so the data are stationary from the first time point.

### R Function Arguments

The simulation functions take covariance matrices as lower triangular
Cholesky factors (the arguments ending in `_l`).

\
`n`\
`#> [1] 10`\
`time`\
`#> [1] 1000`\
`delta_t`\
`#> [1] 0.1`\
`mu0`\
`#> [1] 0 0 0`\
`sigma0`\
`#>           [,1]      [,2]      [,3]`\
`#> [1,] 0.3425148 0.3296023 0.0343817`\
`#> [2,] 0.3296023 0.5664625 0.2545955`\
`#> [3,] 0.0343817 0.2545955 0.2999909`\
`sigma0_l`` ``# sigma0_l <- t(chol(sigma0))`\
`#>            [,1]      [,2]      [,3]`\
`#> [1,] 0.58524763 0.0000000 0.0000000`\
`#> [2,] 0.56318429 0.4992855 0.0000000`\
`#> [3,] 0.05874726 0.4436540 0.3157701`\
`mu`\
`#> [1] 0 0 0`\
`phi`\
`#>        [,1]   [,2]   [,3]`\
`#> [1,] -0.357  0.000  0.000`\
`#> [2,]  0.771 -0.511  0.000`\
`#> [3,] -0.450  0.729 -0.693`\
`sigma`\
`#>             [,1]       [,2]        [,3]`\
`#> [1,]  0.24455556 0.02201587 -0.05004762`\
`#> [2,]  0.02201587 0.07067800  0.01539456`\
`#> [3,] -0.05004762 0.01539456  0.07553061`\
`sigma_l`` ``# sigma_l <- t(chol(sigma))`\
`#>             [,1]      [,2]     [,3]`\
`#> [1,]  0.49452559 0.0000000 0.000000`\
`#> [2,]  0.04451917 0.2620993 0.000000`\
`#> [3,] -0.10120330 0.0759256 0.243975`\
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

### Visualizing the Dynamics Without Measurement Error and Process Noise (n = 5 with Different Initial Condition)

To see what \boldsymbol{\Phi} alone does, we first simulate five
individuals with the process noise and the measurement error set to
zero. Each individual starts at a different point, and the trajectories
return to the equilibrium at a speed set by \boldsymbol{\Phi}.

![](fig-vignettes-ou-no-error-ou-1.png)![](fig-vignettes-ou-no-error-ou-2.png)![](fig-vignettes-ou-no-error-ou-3.png)

### Using the `SimSSMOUFixed` Function from the `simStateSpace` Package to Simulate Data

Now we add the process noise and the measurement error and simulate the
full data set.
[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) returns
the data in long format, one row per individual and time point, with the
columns `id`, `time`, `y1`, `y2`, and `y3`. The `time` column holds the
actual measurement times (0, 0.1, 0.2, and so on), which the
continuous-time model uses.

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`simStateSpace`](https://github.com/jeksterslab/simStateSpace)`)`\
`sim`` ``<-`` `[`SimSSMOUFixed`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMOUFixed.md)`(`\
`  n ``=`` ``n``,`\
`  time ``=`` ``time``,`\
`  delta_t ``=`` ``delta_t``,`\
`  mu0 ``=`` ``mu0``,`\
`  sigma0_l ``=`` ``sigma0_l``,`\
`  mu ``=`` ``mu``,`\
`  phi ``=`` ``phi``,`\
`  sigma_l ``=`` ``sigma_l``,`\
`  nu ``=`` ``nu``,`\
`  lambda ``=`` ``lambda``,`\
`  theta_l ``=`` ``theta_l``,`\
`  type ``=`` ``0`\
`)`\
`data`` ``<-`` `[`as.data.frame`](https://rdrr.io/r/base/as.data.frame.html)`(``sim``)`\
[`head`](https://rdrr.io/r/utils/head.html)`(``data``)`\
`#>   id time          y1         y2         y3`\
`#> 1  1  0.0  0.45047365 -1.2185550  0.6708638`\
`#> 2  1  0.1 -0.84190461  0.1242594  0.1813493`\
`#> 3  1  0.2  0.47289651 -0.2398710  0.5995107`\
`#> 4  1  0.3  0.04089817 -0.6547109  0.4674929`\
`#> 5  1  0.4 -1.37222946 -0.2010512 -0.3341885`\
`#> 6  1  0.5 -0.62410106  0.5262251 -0.1892906`\
[`summary`](https://rdrr.io/r/base/summary.html)`(``data``)`\
`#>        id            time             y1                 y2         `\
`#>  Min.   : 1.0   Min.   : 0.00   Min.   :-2.25375   Min.   :-2.8035  `\
`#>  1st Qu.: 3.0   1st Qu.:24.98   1st Qu.:-0.40258   1st Qu.:-0.4475  `\
`#>  Median : 5.5   Median :49.95   Median : 0.07429   Median : 0.1259  `\
`#>  Mean   : 5.5   Mean   :49.95   Mean   : 0.07369   Mean   : 0.1083  `\
`#>  3rd Qu.: 8.0   3rd Qu.:74.92   3rd Qu.: 0.55044   3rd Qu.: 0.6641  `\
`#>  Max.   :10.0   Max.   :99.90   Max.   : 2.74461   Max.   : 3.0278  `\
`#>        y3          `\
`#>  Min.   :-2.56622  `\
`#>  1st Qu.:-0.41002  `\
`#>  Median : 0.04564  `\
`#>  Mean   : 0.04530  `\
`#>  3rd Qu.: 0.51579  `\
`#>  Max.   : 2.54482`\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``sim``)`

![](fig-vignettes-ou-error-ou-1.png)![](fig-vignettes-ou-error-ou-2.png)![](fig-vignettes-ou-error-ou-3.png)

## Model Fitting

The same simulated data are fitted with two programs that estimate state
space models by maximum likelihood with the Kalman filter: `dynr` and
`OpenMx`. The section Population Values and Estimates compares their
estimates with the population values.

### dynr

We fit the model with `dynr`, which estimates state space models by
maximum likelihood. For continuous-time models, `dynr` uses the time
between measurements to get the implied discrete-time model for each
interval, then applies the Kalman filter.

A `dynr` model is built from pieces that match the equations above: the
data, the initial condition, the measurement model, the dynamic model,
and the noise. Each parameter gets a name (for example, `phi_2_1` for
\phi\_{21}\`), and the same name used in two places means one shared
parameter. The starting values are set to the population values for
convenience; with real data, they would be rough guesses.

#### Prepare Data

Tell `dynr` which columns hold the individual, the time, and the
observed variables.

\
`dynr_data`` ``<-`` ``dynr``::`[`dynr.data`](https://rdrr.io/pkg/dynr/man/dynr.data.html)`(`\
`  dataframe ``=`` ``data``,`\
`  id ``=`` ``"id"``,`\
`  time ``=`` ``"time"``,`\
`  observed ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"y1"``, ``"y2"``, ``"y3"``)`\
`)`\
`#> Registered S3 method overwritten by 'car':`\
`#>   method           from`\
`#>   na.action.merMod lme4`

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

Each formula is the rate of change of one latent variable: the effects
\phi\_{jk} of the distances of the three latent variables from their
equilibria \mu\_{k}. `isContinuousTime = TRUE` makes this a
continuous-time model.

\
`dynr_dynamics`` ``<-`` ``dynr``::`[`prep.formulaDynamics`](https://rdrr.io/pkg/dynr/man/prep.formulaDynamics.html)`(`\
`  formula ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(`\
`    ``eta_1`` ``~`` ``(``phi_1_1`` ``*`` ``(``eta_1`` ``-`` ``mu_1_1``)``)`` ``+`` ``(``phi_1_2`` ``*`` ``(``eta_2`` ``-`` ``mu_2_1``)``)`` ``+`` ``(``phi_1_3`` ``*`` ``(``eta_3`` ``-`` ``mu_3_1``)``)``,`\
`    ``eta_2`` ``~`` ``(``phi_2_1`` ``*`` ``(``eta_1`` ``-`` ``mu_1_1``)``)`` ``+`` ``(``phi_2_2`` ``*`` ``(``eta_2`` ``-`` ``mu_2_1``)``)`` ``+`` ``(``phi_2_3`` ``*`` ``(``eta_3`` ``-`` ``mu_3_1``)``)``,`\
`    ``eta_3`` ``~`` ``(``phi_3_1`` ``*`` ``(``eta_1`` ``-`` ``mu_1_1``)``)`` ``+`` ``(``phi_3_2`` ``*`` ``(``eta_2`` ``-`` ``mu_2_1``)``)`` ``+`` ``(``phi_3_3`` ``*`` ``(``eta_3`` ``-`` ``mu_3_1``)``)`\
`  ``)``,`\
`  startval ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(`\
`    mu_1_1 ``=`` ``mu``[``1``]``, mu_2_1 ``=`` ``mu``[``2``]``, mu_3_1 ``=`` ``mu``[``3``]``,`\
`    phi_1_1 ``=`` ``phi``[``1``, ``1``]``, phi_1_2 ``=`` ``phi``[``1``, ``2``]``, phi_1_3 ``=`` ``phi``[``1``, ``3``]``,`\
`    phi_2_1 ``=`` ``phi``[``2``, ``1``]``, phi_2_2 ``=`` ``phi``[``2``, ``2``]``, phi_2_3 ``=`` ``phi``[``2``, ``3``]``,`\
`    phi_3_1 ``=`` ``phi``[``3``, ``1``]``, phi_3_2 ``=`` ``phi``[``3``, ``2``]``, phi_3_3 ``=`` ``phi``[``3``, ``3``]`\
`  ``)``,`\
`  isContinuousTime ``=`` ``TRUE`\
`)`

#### Prepare Process Noise

The diffusion covariance \boldsymbol{\Sigma} is estimated in full. The
measurement error covariance \boldsymbol{\Theta} is diagonal: the three
error variances are estimated, and the error covariances are fixed at
zero.

\
`dynr_noise`` ``<-`` ``dynr``::`[`prep.noise`](https://rdrr.io/pkg/dynr/man/prep.noise.html)`(`\
`  values.latent ``=`` ``sigma``,`\
`  params.latent ``=`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(`\
`    data ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(`\
`      ``"sigma_1_1"``, ``"sigma_2_1"``, ``"sigma_3_1"``,`\
`      ``"sigma_2_1"``, ``"sigma_2_2"``, ``"sigma_3_2"``,`\
`      ``"sigma_3_1"``, ``"sigma_3_2"``, ``"sigma_3_3"`\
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
`  outfile ``=`` ``"ou.c"`\
`)`

Add lower and upper bounds on the elements of \boldsymbol{\Phi} to keep
the optimizer away from implausible values.

\
`model``$``lb``[`\
`  `[`c`](https://rdrr.io/r/base/c.html)`(`\
`    ``"phi_1_1"``,`\
`    ``"phi_1_2"``,`\
`    ``"phi_1_3"``,`\
`    ``"phi_2_1"``,`\
`    ``"phi_2_2"``,`\
`    ``"phi_2_3"``,`\
`    ``"phi_3_1"``,`\
`    ``"phi_3_2"``,`\
`    ``"phi_3_3"`\
`  ``)`\
`]`` ``<-`` ``-``1.5`\
`model``$``ub``[`\
`  `[`c`](https://rdrr.io/r/base/c.html)`(`\
`    ``"phi_1_1"``,`\
`    ``"phi_1_2"``,`\
`    ``"phi_1_3"``,`\
`    ``"phi_2_1"``,`\
`    ``"phi_2_2"``,`\
`    ``"phi_2_3"``,`\
`    ``"phi_3_1"``,`\
`    ``"phi_3_2"``,`\
`    ``"phi_3_3"`\
`  ``)`\
`]`` ``<-`` ``+``1.5`

The plot below shows the model equations with the parameter names.

![](fig-vignettes-ou-model-ou-1.png)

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
`#> Original fitted parameters:  0.07988809 0.124051 0.05615813 -0.1874404 `\
`#> -0.1758843 0.1130031 0.7736416 -0.5271892 0.02709904 -0.472354 0.7350497 `\
`#> -0.7071346 -1.537575 0.1241972 -0.2360881 -2.564711 0.2492906 -2.822254 `\
`#> -1.604674 -1.658794 -1.602051 -0.1749069 -0.08933519 0.1535826 -1.883992 `\
`#> 1.880919 1.149949 -1.098288 1.111628 -15.38195 `\
`#> `\
`#> Transformed fitted parameters:  0.07988809 0.124051 0.05615813 -0.1874404 `\
`#> -0.1758843 0.1130031 0.7736416 -0.5271892 0.02709904 -0.472354 0.7350497 `\
`#> -0.7071346 0.2149015 0.02669017 -0.05073569 0.08025626 0.01287954 0.07623141 `\
`#> 0.200955 0.1903684 0.2014829 -0.1749069 -0.08933519 0.1535826 0.1519822 `\
`#> 0.2858662 0.1747717 0.8711326 0.6993942 0.6130176 `\
`#> `\
`#> Doing end processing`\
`#> Warning in sqrt(diag(x$inv.hessian)): NaNs produced`\
`#> Successful trial`\
`#> Total Time: 4.037752 `\
`#> Backend Time: 4.031157`

\
`# keep the dynr model for the refit in All Methods`\
`dynr_model`` ``<-`` ``model`

#### Summary

The summary lists each estimate with its standard error, t value,
confidence interval, and p value.

\
[`summary`](https://rdrr.io/r/base/summary.html)`(``results``)`\
`#> Coefficients:`\
`#>             Estimate Std. Error t value  ci.lower  ci.upper            Pr(>|t|)`\
`#> mu_1_1      0.079888   0.040123   1.991  0.001248  0.158528              0.0233`\
`#> mu_2_1      0.124051   0.065562   1.892 -0.004449  0.252551              0.0293`\
`#> mu_3_1      0.056158   0.042717   1.315 -0.027565  0.139882              0.0943`\
`#> phi_1_1    -0.187440   0.120246  -1.559 -0.423118  0.048237              0.0595`\
`#> phi_1_2    -0.175884   0.101975  -1.725 -0.375751  0.023983              0.0423`\
`#> phi_1_3     0.113003   0.080081   1.411 -0.043953  0.269959              0.0791`\
`#> phi_2_1     0.773642   0.076005  10.179  0.624674  0.922609 <0.0000000000000002`\
`#> phi_2_2    -0.527189   0.066015  -7.986 -0.656576 -0.397802 <0.0000000000000002`\
`#> phi_2_3     0.027099   0.052543   0.516 -0.075883  0.130081              0.3030`\
`#> phi_3_1    -0.472354   0.077511  -6.094 -0.624273 -0.320435 <0.0000000000000002`\
`#> phi_3_2     0.735050   0.067238  10.932  0.603267  0.866833 <0.0000000000000002`\
`#> phi_3_3    -0.707135   0.053691 -13.170 -0.812367 -0.601902 <0.0000000000000002`\
`#> sigma_1_1   0.214902   0.020291  10.591  0.175131  0.254672 <0.0000000000000002`\
`#> sigma_2_1   0.026690   0.008148   3.276  0.010721  0.042660              0.0005`\
`#> sigma_3_1  -0.050736   0.008387  -6.049 -0.067175 -0.034297 <0.0000000000000002`\
`#> sigma_2_2   0.080256   0.006723  11.937  0.067079  0.093434 <0.0000000000000002`\
`#> sigma_3_2   0.012880   0.004613   2.792  0.003838  0.021921              0.0026`\
`#> sigma_3_3   0.076231   0.006754  11.287  0.062994  0.089469 <0.0000000000000002`\
`#> theta_1_1   0.200955   0.003716  54.077  0.193672  0.208238 <0.0000000000000002`\
`#> theta_2_2   0.190368   0.003058  62.244  0.184374  0.196363 <0.0000000000000002`\
`#> theta_3_3   0.201483   0.003214  62.684  0.195183  0.207783 <0.0000000000000002`\
`#> mu0_1_1    -0.174907   0.146105  -1.197 -0.461267  0.111454              0.1156`\
`#> mu0_2_1    -0.089335   0.305799  -0.292 -0.688689  0.510019              0.3851`\
`#> mu0_3_1     0.153583   0.259292   0.592 -0.354620  0.661785              0.2768`\
`#> sigma0_1_1  0.151982   0.093105   1.632 -0.030500  0.334465              0.0513`\
`#> sigma0_2_1  0.285866   0.163817   1.745 -0.035210  0.606942              0.0405`\
`#> sigma0_3_1  0.174772   0.127061   1.375 -0.074263  0.423806              0.0845`\
`#> sigma0_2_2  0.871133   0.417481   2.087  0.052884  1.689381              0.0185`\
`#> sigma0_3_2  0.699394   0.338857   2.064  0.035247  1.363541              0.0195`\
`#> sigma0_3_3  0.613018   0.305313   2.008  0.014614  1.211421              0.0223`\
`#>               `\
`#> mu_1_1     *  `\
`#> mu_2_1     *  `\
`#> mu_3_1     .  `\
`#> phi_1_1    .  `\
`#> phi_1_2    *  `\
`#> phi_1_3    .  `\
`#> phi_2_1    ***`\
`#> phi_2_2    ***`\
`#> phi_2_3       `\
`#> phi_3_1    ***`\
`#> phi_3_2    ***`\
`#> phi_3_3    ***`\
`#> sigma_1_1  ***`\
`#> sigma_2_1  ***`\
`#> sigma_3_1  ***`\
`#> sigma_2_2  ***`\
`#> sigma_3_2  ** `\
`#> sigma_3_3  ***`\
`#> theta_1_1  ***`\
`#> theta_2_2  ***`\
`#> theta_3_3  ***`\
`#> mu0_1_1       `\
`#> mu0_2_1       `\
`#> mu0_3_1       `\
`#> sigma0_1_1 .  `\
`#> sigma0_2_1 *  `\
`#> sigma0_3_1 .  `\
`#> sigma0_2_2 *  `\
`#> sigma0_3_2 *  `\
`#> sigma0_3_3 *  `\
`#> ---`\
`#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1`\
`#> `\
`#> -2 log-likelihood value at convergence = 42578.66`\
`#> AIC = 42638.66`\
`#> BIC = 42854.97`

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

The model is in continuous time, so the discrete-time matrices `A`, `B`,
and `Q` are the exact discretization of the drift matrix
\boldsymbol{\Phi}, the equilibrium \boldsymbol{\mu}, and the diffusion
matrix \boldsymbol{\Sigma} over the interval \Delta\_{t}, written as
OpenMx algebras: \boldsymbol{A} = \exp \left( \boldsymbol{\Phi}
\Delta\_{t} \right), \boldsymbol{B} = \left( \boldsymbol{I} -
\boldsymbol{A} \right) \boldsymbol{\mu}, and \boldsymbol{Q} from the
matrix exponential of a block matrix (Van Loan, 1978). The free
parameters are still \boldsymbol{\Phi}, \boldsymbol{\mu}, and
\boldsymbol{\Sigma}, with the dynr labels. We use the discrete-time
expectation with these algebras rather than
[`OpenMx::mxExpectationStateSpaceContinuousTime()`](https://rdrr.io/pkg/OpenMx/man/mxExpectationStateSpaceContinuousTime.html):
in our checks with OpenMx 2.22.11, its process noise covariance over an
interval did not match the exact one when \boldsymbol{\Phi} is not
symmetric. The matrix exponential
[`omxExponential()`](https://rdrr.io/pkg/OpenMx/man/expm.html) in the
algebras is also evaluated in R, so OpenMx is attached.

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`OpenMx`](https://openmx.ssri.psu.edu/)`)`\
`observed`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"y1"``, ``"y2"``, ``"y3"``)`\
`states`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"eta_1"``, ``"eta_2"``, ``"eta_3"``)`\
`labels_phi`` ``<-`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(`\
`  data ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(`\
`    ``"phi_1_1"``, ``"phi_2_1"``, ``"phi_3_1"``,`\
`    ``"phi_1_2"``, ``"phi_2_2"``, ``"phi_3_2"``,`\
`    ``"phi_1_3"``, ``"phi_2_3"``, ``"phi_3_3"`\
`  ``)``,`\
`  nrow ``=`` ``3`\
`)`\
`labels_sigma`` ``<-`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(`\
`  data ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(`\
`    ``"sigma_1_1"``, ``"sigma_2_1"``, ``"sigma_3_1"``,`\
`    ``"sigma_2_1"``, ``"sigma_2_2"``, ``"sigma_3_2"``,`\
`    ``"sigma_3_1"``, ``"sigma_3_2"``, ``"sigma_3_3"`\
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
`mx_phi`` ``<-`` ``OpenMx``::`[`mxMatrix`](https://rdrr.io/pkg/OpenMx/man/mxMatrix.html)`(`\
`  type ``=`` ``"Full"``,`\
`  nrow ``=`` ``3``,`\
`  ncol ``=`` ``3``,`\
`  free ``=`` ``TRUE``,`\
`  values ``=`` ``phi``,`\
`  labels ``=`` ``labels_phi``,`\
`  name ``=`` ``"phi"`\
`)`\
`mx_mu`` ``<-`` ``OpenMx``::`[`mxMatrix`](https://rdrr.io/pkg/OpenMx/man/mxMatrix.html)`(`\
`  type ``=`` ``"Full"``,`\
`  nrow ``=`` ``3``,`\
`  ncol ``=`` ``1``,`\
`  free ``=`` ``TRUE``,`\
`  values ``=`` ``mu``,`\
`  labels ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"mu_1_1"``, ``"mu_2_1"``, ``"mu_3_1"``)``,`\
`  name ``=`` ``"mu"`\
`)`\
`mx_sigma`` ``<-`` ``OpenMx``::`[`mxMatrix`](https://rdrr.io/pkg/OpenMx/man/mxMatrix.html)`(`\
`  type ``=`` ``"Full"``,`\
`  nrow ``=`` ``3``,`\
`  ncol ``=`` ``3``,`\
`  free ``=`` ``TRUE``,`\
`  values ``=`` ``sigma``,`\
`  labels ``=`` ``labels_sigma``,`\
`  name ``=`` ``"sigma"`\
`)`\
`mx_delta_t`` ``<-`` ``OpenMx``::`[`mxMatrix`](https://rdrr.io/pkg/OpenMx/man/mxMatrix.html)`(`\
`  type ``=`` ``"Full"``,`\
`  nrow ``=`` ``1``,`\
`  ncol ``=`` ``1``,`\
`  free ``=`` ``FALSE``,`\
`  values ``=`` ``delta_t``,`\
`  name ``=`` ``"delta_t"`\
`)`\
`mx_i`` ``<-`` ``OpenMx``::`[`mxMatrix`](https://rdrr.io/pkg/OpenMx/man/mxMatrix.html)`(`\
`  type ``=`` ``"Full"``,`\
`  nrow ``=`` ``3``,`\
`  ncol ``=`` ``3``,`\
`  free ``=`` ``FALSE``,`\
`  values ``=`` `[`diag`](https://rdrr.io/r/base/diag.html)`(``3``)``,`\
`  name ``=`` ``"I"`\
`)`\
`mx_z`` ``<-`` ``OpenMx``::`[`mxMatrix`](https://rdrr.io/pkg/OpenMx/man/mxMatrix.html)`(`\
`  type ``=`` ``"Full"``,`\
`  nrow ``=`` ``3``,`\
`  ncol ``=`` ``3``,`\
`  free ``=`` ``FALSE``,`\
`  values ``=`` ``0``,`\
`  name ``=`` ``"Z"`\
`)`\
`# exact discretization over delta_t`\
`mx_a`` ``<-`` ``OpenMx``::`[`mxAlgebra`](https://rdrr.io/pkg/OpenMx/man/mxAlgebra.html)`(`\
`  expression ``=`` `[`omxExponential`](https://rdrr.io/pkg/OpenMx/man/expm.html)`(``phi`` ``*`` ``delta_t``)``,`\
`  name ``=`` ``"A"`\
`)`\
`mx_b`` ``<-`` ``OpenMx``::`[`mxAlgebra`](https://rdrr.io/pkg/OpenMx/man/mxAlgebra.html)`(`\
`  expression ``=`` ``(``I`` ``-`` ``A``)`` `[`%*%`](https://rdrr.io/r/base/matmult.html)` ``mu``,`\
`  name ``=`` ``"B"`\
`)`\
`mx_vanloan`` ``<-`` ``OpenMx``::`[`mxAlgebra`](https://rdrr.io/pkg/OpenMx/man/mxAlgebra.html)`(`\
`  expression ``=`` `[`omxExponential`](https://rdrr.io/pkg/OpenMx/man/expm.html)`(`\
`    `[`rbind`](https://rdrr.io/r/base/cbind.html)`(`[`cbind`](https://rdrr.io/r/base/cbind.html)`(``-``phi``, ``sigma``)``, `[`cbind`](https://rdrr.io/r/base/cbind.html)`(``Z``, `[`t`](https://rdrr.io/r/base/t.html)`(``phi``)``)``)`` ``*`` ``delta_t`\
`  ``)``,`\
`  name ``=`` ``"vanloan"`\
`)`\
`mx_q`` ``<-`` ``OpenMx``::`[`mxAlgebra`](https://rdrr.io/pkg/OpenMx/man/mxAlgebra.html)`(`\
`  expression ``=`` `[`t`](https://rdrr.io/r/base/t.html)`(``vanloan``[``4``:``6``, ``4``:``6``]``)`` `[`%*%`](https://rdrr.io/r/base/matmult.html)` ``vanloan``[``1``:``3``, ``4``:``6``]``,`\
`  name ``=`` ``"Q"`\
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
whose matrices are those of the parent model (`ou.A`, and so on), and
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
  A = "ou.A",
  B = "ou.B",
  C = "ou.C",
  D = "ou.D",
  Q = "ou.Q",
  R = "ou.R",
  x0 = "ou.x0",
  P0 = "ou.P0",
  u = "ou.u"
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
  name = "ou",
  mx_phi,
  mx_mu,
  mx_sigma,
  mx_delta_t,
  mx_i,
  mx_z,
  mx_a,
  mx_b,
  mx_vanloan,
  mx_q,
  mx_c,
  mx_d,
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
Fit attempt 0, fit=42576.4703333798, new current best! (was 42613.6788240613)
                                                                             
#> 
#>  Solution found!  Final fit=42576.47 (started at 42613.679)  (1 attempt(s): 1 valid, 0 errors)
summary(fit_mx_ssm)
#> Summary of ou 
#>  
#> free parameters:
#>          name matrix row col    Estimate   Std.Error A
#> 1     phi_1_1    phi   1   1 -0.16850882 0.117043788  
#> 2     phi_2_1    phi   2   1  0.76884882 0.076279201  
#> 3     phi_3_1    phi   3   1 -0.47056428 0.076570898  
#> 4     phi_1_2    phi   1   2 -0.19185499 0.099496277  
#> 5     phi_2_2    phi   2   2 -0.52319677 0.066272183  
#> 6     phi_3_2    phi   3   2  0.73380255 0.066390262  
#> 7     phi_1_3    phi   1   3  0.12480768 0.078484527  
#> 8     phi_2_3    phi   2   3  0.02442465 0.052688406  
#> 9     phi_3_3    phi   3   3 -0.70641813 0.053032768  
#> 10     mu_1_1     mu   1   1  0.08214051 0.040341325  
#> 11     mu_2_1     mu   2   1  0.12784645 0.065909526  
#> 12     mu_3_1     mu   3   1  0.05844648 0.042948484  
#> 13  sigma_1_1  sigma   1   1  0.21217480 0.019676511  
#> 14  sigma_2_1  sigma   2   1  0.02745190 0.008068935  
#> 15  sigma_3_1  sigma   3   1 -0.05101440 0.008302757  
#> 16  sigma_2_2  sigma   2   2  0.08000495 0.006683039  
#> 17  sigma_3_2  sigma   3   2  0.01292487 0.004582842  
#> 18  sigma_3_3  sigma   3   3  0.07623374 0.006743789  
#> 19  theta_1_1      R   1   1  0.20126109 0.003700793  
#> 20  theta_2_2      R   2   2  0.19046526 0.003059873  
#> 21  theta_3_3      R   3   3  0.20154931 0.003214442  
#> 22    mu0_1_1    mu0   1   1 -0.17463706 0.141702022  
#> 23    mu0_2_1    mu0   2   1 -0.08864547 0.300864644  
#> 24    mu0_3_1    mu0   3   1  0.15415531 0.255747594  
#> 25 sigma0_1_1 sigma0   1   1  0.14249897 0.089476694  
#> 26 sigma0_2_1 sigma0   2   1  0.29590057 0.163034418  
#> 27 sigma0_3_1 sigma0   3   1  0.16629285 0.125242573  
#> 28 sigma0_2_2 sigma0   2   2  0.86075100 0.403568948  
#> 29 sigma0_3_2 sigma0   3   2  0.70858386 0.329047741  
#> 30 sigma0_3_3 sigma0   3   3  0.60549705 0.292442361  
#> 
#> Model Statistics: 
#>                |  Parameters  |  Degrees of Freedom  |  Fit (-2lnL units)
#>        Model:             30                  29970              42576.47
#>    Saturated:             NA                     NA                    NA
#> Independence:             NA                     NA                    NA
#> Number of observations/statistics: 10000/30000
#> 
#> Information Criteria: 
#>       |  df Penalty  |  Parameters Penalty  |  Sample-Size Adjusted
#> AIC:      -17363.53               42636.47                 42636.66
#> BIC:     -233457.43               42852.78                 42757.44
#> To get additional fit indices, see help(mxRefModels)
#> timestamp: 2026-11-30 03:41:55 
#> Wall clock time: 62.07602 secs 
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
| mu_1_1     |      0.000 |    0.080 | 0.040 |  0.080 |  0.001 |  0.159 | FALSE  |
| mu_2_1     |      0.000 |    0.124 | 0.066 |  0.124 | -0.004 |  0.253 | TRUE   |
| mu_3_1     |      0.000 |    0.056 | 0.043 |  0.056 | -0.028 |  0.140 | TRUE   |
| phi_1_1    |     -0.357 |   -0.187 | 0.120 |  0.170 | -0.423 |  0.048 | TRUE   |
| phi_1_2    |      0.000 |   -0.176 | 0.102 | -0.176 | -0.376 |  0.024 | TRUE   |
| phi_1_3    |      0.000 |    0.113 | 0.080 |  0.113 | -0.044 |  0.270 | TRUE   |
| phi_2_1    |      0.771 |    0.774 | 0.076 |  0.003 |  0.625 |  0.923 | TRUE   |
| phi_2_2    |     -0.511 |   -0.527 | 0.066 | -0.016 | -0.657 | -0.398 | TRUE   |
| phi_2_3    |      0.000 |    0.027 | 0.053 |  0.027 | -0.076 |  0.130 | TRUE   |
| phi_3_1    |     -0.450 |   -0.472 | 0.078 | -0.022 | -0.624 | -0.320 | TRUE   |
| phi_3_2    |      0.729 |    0.735 | 0.067 |  0.006 |  0.603 |  0.867 | TRUE   |
| phi_3_3    |     -0.693 |   -0.707 | 0.054 | -0.014 | -0.812 | -0.602 | TRUE   |
| sigma_1_1  |      0.245 |    0.215 | 0.020 | -0.030 |  0.175 |  0.255 | TRUE   |
| sigma_2_1  |      0.022 |    0.027 | 0.008 |  0.005 |  0.011 |  0.043 | TRUE   |
| sigma_3_1  |     -0.050 |   -0.051 | 0.008 | -0.001 | -0.067 | -0.034 | TRUE   |
| sigma_2_2  |      0.071 |    0.080 | 0.007 |  0.010 |  0.067 |  0.093 | TRUE   |
| sigma_3_2  |      0.015 |    0.013 | 0.005 | -0.003 |  0.004 |  0.022 | TRUE   |
| sigma_3_3  |      0.076 |    0.076 | 0.007 |  0.001 |  0.063 |  0.089 | TRUE   |
| theta_1_1  |      0.200 |    0.201 | 0.004 |  0.001 |  0.194 |  0.208 | TRUE   |
| theta_2_2  |      0.200 |    0.190 | 0.003 | -0.010 |  0.184 |  0.196 | FALSE  |
| theta_3_3  |      0.200 |    0.201 | 0.003 |  0.001 |  0.195 |  0.208 | TRUE   |
| mu0_1_1    |      0.000 |   -0.175 | 0.146 | -0.175 | -0.461 |  0.111 | TRUE   |
| mu0_2_1    |      0.000 |   -0.089 | 0.306 | -0.089 | -0.689 |  0.510 | TRUE   |
| mu0_3_1    |      0.000 |    0.154 | 0.259 |  0.154 | -0.355 |  0.662 | TRUE   |
| sigma0_1_1 |      0.343 |    0.152 | 0.093 | -0.191 | -0.031 |  0.334 | FALSE  |
| sigma0_2_1 |      0.330 |    0.286 | 0.164 | -0.044 | -0.035 |  0.607 | TRUE   |
| sigma0_3_1 |      0.034 |    0.175 | 0.127 |  0.140 | -0.074 |  0.424 | TRUE   |
| sigma0_2_2 |      0.566 |    0.871 | 0.417 |  0.305 |  0.053 |  1.689 | TRUE   |
| sigma0_3_2 |      0.255 |    0.699 | 0.339 |  0.445 |  0.035 |  1.364 | TRUE   |
| sigma0_3_3 |      0.300 |    0.613 | 0.305 |  0.313 |  0.015 |  1.211 | TRUE   |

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
| mu_1_1     |      0.000 |    0.082 | 0.040 |  0.082 |  0.003 |  0.161 | FALSE  |
| mu_2_1     |      0.000 |    0.128 | 0.066 |  0.128 | -0.001 |  0.257 | TRUE   |
| mu_3_1     |      0.000 |    0.058 | 0.043 |  0.058 | -0.026 |  0.143 | TRUE   |
| phi_1_1    |     -0.357 |   -0.169 | 0.117 |  0.188 | -0.398 |  0.061 | TRUE   |
| phi_1_2    |      0.000 |   -0.192 | 0.099 | -0.192 | -0.387 |  0.003 | TRUE   |
| phi_1_3    |      0.000 |    0.125 | 0.078 |  0.125 | -0.029 |  0.279 | TRUE   |
| phi_2_1    |      0.771 |    0.769 | 0.076 | -0.002 |  0.619 |  0.918 | TRUE   |
| phi_2_2    |     -0.511 |   -0.523 | 0.066 | -0.012 | -0.653 | -0.393 | TRUE   |
| phi_2_3    |      0.000 |    0.024 | 0.053 |  0.024 | -0.079 |  0.128 | TRUE   |
| phi_3_1    |     -0.450 |   -0.471 | 0.077 | -0.021 | -0.621 | -0.320 | TRUE   |
| phi_3_2    |      0.729 |    0.734 | 0.066 |  0.005 |  0.604 |  0.864 | TRUE   |
| phi_3_3    |     -0.693 |   -0.706 | 0.053 | -0.013 | -0.810 | -0.602 | TRUE   |
| sigma_1_1  |      0.245 |    0.212 | 0.020 | -0.032 |  0.174 |  0.251 | TRUE   |
| sigma_2_1  |      0.022 |    0.027 | 0.008 |  0.005 |  0.012 |  0.043 | TRUE   |
| sigma_3_1  |     -0.050 |   -0.051 | 0.008 | -0.001 | -0.067 | -0.035 | TRUE   |
| sigma_2_2  |      0.071 |    0.080 | 0.007 |  0.009 |  0.067 |  0.093 | TRUE   |
| sigma_3_2  |      0.015 |    0.013 | 0.005 | -0.002 |  0.004 |  0.022 | TRUE   |
| sigma_3_3  |      0.076 |    0.076 | 0.007 |  0.001 |  0.063 |  0.089 | TRUE   |
| theta_1_1  |      0.200 |    0.201 | 0.004 |  0.001 |  0.194 |  0.209 | TRUE   |
| theta_2_2  |      0.200 |    0.190 | 0.003 | -0.010 |  0.184 |  0.196 | FALSE  |
| theta_3_3  |      0.200 |    0.202 | 0.003 |  0.002 |  0.195 |  0.208 | TRUE   |
| mu0_1_1    |      0.000 |   -0.175 | 0.142 | -0.175 | -0.452 |  0.103 | TRUE   |
| mu0_2_1    |      0.000 |   -0.089 | 0.301 | -0.089 | -0.678 |  0.501 | TRUE   |
| mu0_3_1    |      0.000 |    0.154 | 0.256 |  0.154 | -0.347 |  0.655 | TRUE   |
| sigma0_1_1 |      0.343 |    0.142 | 0.089 | -0.200 | -0.033 |  0.318 | FALSE  |
| sigma0_2_1 |      0.330 |    0.296 | 0.163 | -0.034 | -0.024 |  0.615 | TRUE   |
| sigma0_3_1 |      0.034 |    0.166 | 0.125 |  0.132 | -0.079 |  0.412 | TRUE   |
| sigma0_2_2 |      0.566 |    0.861 | 0.404 |  0.294 |  0.070 |  1.652 | TRUE   |
| sigma0_3_2 |      0.255 |    0.709 | 0.329 |  0.454 |  0.064 |  1.354 | TRUE   |
| sigma0_3_3 |      0.300 |    0.605 | 0.292 |  0.306 |  0.032 |  1.179 | TRUE   |

Population values and OpenMx state space estimates (one simulated data
set) {.table style="width:99%;"}

### All Methods

The estimates of every method side by side. The methods maximize the
same likelihood, so their estimates should agree closely. From the
starting values above, the `dynr` optimizer stops slightly before the
optimum: the likelihood is flat in the means, so some of its estimates
differ from those of `OpenMx` in the third decimal at the same -2
log-likelihood. Started from the `OpenMx` estimates, `dynr` stays at the
optimum and agrees with `OpenMx`. The table uses this refit, so its
`dynr` column is not an independent fit.

\
`dynr_model``$``xstart`` ``<-`` ``mx_ssm_est``[``dynr_model``$``param.names``]`\
`` #> Error in `chol.default()`: ``\
`#> ! the leading minor of order 3 is not positive`\
`dynr_refit`` ``<-`` ``dynr``::`[`dynr.cook`](https://rdrr.io/pkg/dynr/man/dynr.cook.html)`(`\
`  ``dynr_model``,`\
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
`#> Original fitted parameters:  0.07988809 0.124051 0.05615813 -0.1874404 `\
`#> -0.1758843 0.1130031 0.7736416 -0.5271892 0.02709904 -0.472354 0.7350497 `\
`#> -0.7071346 -1.537575 0.1241972 -0.2360881 -2.564711 0.2492906 -2.822254 `\
`#> -1.604674 -1.658794 -1.602051 -0.1749069 -0.08933519 0.1535826 -1.883992 `\
`#> 1.880919 1.149949 -1.098288 1.111628 -15.38195 `\
`#> `\
`#> Transformed fitted parameters:  0.07988809 0.124051 0.05615813 -0.1874404 `\
`#> -0.1758843 0.1130031 0.7736416 -0.5271892 0.02709904 -0.472354 0.7350497 `\
`#> -0.7071346 0.2149015 0.02669017 -0.05073569 0.08025626 0.01287954 0.07623141 `\
`#> 0.200955 0.1903684 0.2014829 -0.1749069 -0.08933519 0.1535826 0.1519822 `\
`#> 0.2858662 0.1747717 0.8711326 0.6993942 0.6130176 `\
`#> `\
`#> Doing end processing`\
`#> Warning in sqrt(diag(x$inv.hessian)): NaNs produced`\
`#> Successful trial`\
`#> Total Time: 4.119312 `\
`#> Backend Time: 4.113184`\
`dynr_est`` ``<-`` `[`coef`](https://rdrr.io/r/stats/coef.html)`(``dynr_refit``)`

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
| mu_1_1     |      0.000 |  0.080 |        0.082 |
| mu_2_1     |      0.000 |  0.124 |        0.128 |
| mu_3_1     |      0.000 |  0.056 |        0.058 |
| phi_1_1    |     -0.357 | -0.187 |       -0.169 |
| phi_1_2    |      0.000 | -0.176 |       -0.192 |
| phi_1_3    |      0.000 |  0.113 |        0.125 |
| phi_2_1    |      0.771 |  0.774 |        0.769 |
| phi_2_2    |     -0.511 | -0.527 |       -0.523 |
| phi_2_3    |      0.000 |  0.027 |        0.024 |
| phi_3_1    |     -0.450 | -0.472 |       -0.471 |
| phi_3_2    |      0.729 |  0.735 |        0.734 |
| phi_3_3    |     -0.693 | -0.707 |       -0.706 |
| sigma_1_1  |      0.245 |  0.215 |        0.212 |
| sigma_2_1  |      0.022 |  0.027 |        0.027 |
| sigma_3_1  |     -0.050 | -0.051 |       -0.051 |
| sigma_2_2  |      0.071 |  0.080 |        0.080 |
| sigma_3_2  |      0.015 |  0.013 |        0.013 |
| sigma_3_3  |      0.076 |  0.076 |        0.076 |
| theta_1_1  |      0.200 |  0.201 |        0.201 |
| theta_2_2  |      0.200 |  0.190 |        0.190 |
| theta_3_3  |      0.200 |  0.201 |        0.202 |
| mu0_1_1    |      0.000 | -0.175 |       -0.175 |
| mu0_2_1    |      0.000 | -0.089 |       -0.089 |
| mu0_3_1    |      0.000 |  0.154 |        0.154 |
| sigma0_1_1 |      0.343 |  0.152 |        0.142 |
| sigma0_2_1 |      0.330 |  0.286 |        0.296 |
| sigma0_3_1 |      0.034 |  0.175 |        0.166 |
| sigma0_2_2 |      0.566 |  0.871 |        0.861 |
| sigma0_3_2 |      0.255 |  0.699 |        0.709 |
| sigma0_3_3 |      0.300 |  0.613 |        0.605 |

Population values and the estimates of every method {.table}

## References

Chow, S.-M., Ho, M. R., Hamaker, E. L., & Dolan, C. V. (2010).
Equivalence and differences between structural equation modeling and
state-space modeling techniques. *Structural Equation Modeling: A
Multidisciplinary Journal*, *17*(2), 303–332.
<https://doi.org/10.1080/10705511003661553>

Chow, S.-M., Losardo, D., Park, J. J., & Molenaar, P. C. M. (2023).
Continuous-time dynamic models: Connections to structural equation
models and other discrete-time models. In R. H. Hoyle (Ed.), *Handbook
of structural equation modeling* (2nd ed.). The Guilford Press.

Hunter, M. D. (2018). State space modeling in an open source, modular,
structural equation modeling environment. *Structural Equation Modeling:
A Multidisciplinary Journal*, *25*(2), 307–324.
<https://doi.org/10.1080/10705511.2017.1369354>

Neale, M. C., Hunter, M. D., Pritikin, J. N., Zahery, M., Brick, T. R.,
Kirkpatrick, R. M., Estabrook, R., Bates, T. C., Maes, H. H., & Boker,
S. M. (2016). OpenMx 2.0: Extended structural equation and statistical
modeling. *Psychometrika*, *81*(2), 535–549.
<https://doi.org/10.1007/s11336-014-9435-8>

Oravecz, Z., Tuerlinckx, F., & Vandekerckhove, J. (2011). A hierarchical
latent stochastic differential equation model for affective dynamics.
*Psychological Methods*, *16*(4), 468–490.
<https://doi.org/10.1037/a0024375>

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

Uhlenbeck, G. E., & Ornstein, L. S. (1930). On the theory of the
brownian motion. *Physical Review*, *36*(5), 823–841.
<https://doi.org/10.1103/physrev.36.823>

Van Loan, C. F. (1978). Computing integrals involving the matrix
exponential. *IEEE Transactions on Automatic Control*, *23*(3), 395–404.
<https://doi.org/10.1109/tac.1978.1101743>
