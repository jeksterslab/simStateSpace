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

Let t = 200 be the number of time points and n = 20 be the number of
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
unit is one day, the 200 occasions span 19.9 days.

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
`#> [1] 20`\
`time`\
`#> [1] 200`\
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
`#>        id             time              y1                 y2          `\
`#>  Min.   : 1.00   Min.   : 0.000   Min.   :-2.32523   Min.   :-2.74966  `\
`#>  1st Qu.: 5.75   1st Qu.: 4.975   1st Qu.:-0.42255   1st Qu.:-0.47646  `\
`#>  Median :10.50   Median : 9.950   Median : 0.03786   Median : 0.07187  `\
`#>  Mean   :10.50   Mean   : 9.950   Mean   : 0.02900   Mean   : 0.05110  `\
`#>  3rd Qu.:15.25   3rd Qu.:14.925   3rd Qu.: 0.50440   3rd Qu.: 0.60034  `\
`#>  Max.   :20.00   Max.   :19.900   Max.   : 2.83007   Max.   : 3.34025  `\
`#>        y3          `\
`#>  Min.   :-2.21155  `\
`#>  1st Qu.:-0.40887  `\
`#>  Median : 0.05080  `\
`#>  Mean   : 0.03877  `\
`#>  3rd Qu.: 0.48663  `\
`#>  Max.   : 2.41722`\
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

Each formula is the rate of change of one latent variable: the effects
\phi\_{jk} of the distances of the three latent variables from their
equilibria \mu\_{k}. `isContinuousTime = TRUE` makes this a
continuous-time model.

\
`dynr_dynamics`` ``<-`` ``dynr``::`[`prep.formulaDynamics`](https://rdrr.io/pkg/dynr/man/prep.formulaDynamics.html)`(`\
`  formula ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(``  `\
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
`#> Original fitted parameters:  0.04453363 0.08856389 0.06813775 -0.5521312 `\
`#> 0.1303047 -0.0996167 0.727938 -0.5185898 0.03933821 -0.3030786 0.5851193 `\
`#> -0.6173479 -1.303881 0.08605219 -0.262755 -2.464431 0.2152273 -2.902729 `\
`#> -1.609825 -1.670047 -1.614771 -0.02739764 -0.06026381 0.01111081 -1.629413 `\
`#> 0.2759732 -0.2202999 -1.088847 0.8154501 -1.708962 `\
`#> `\
`#> Transformed fitted parameters:  0.04453363 0.08856389 0.06813775 -0.5521312 `\
`#> 0.1303047 -0.0996167 0.727938 -0.5185898 0.03933821 -0.3030786 0.5851193 `\
`#> -0.6173479 0.2714761 0.02336111 -0.0713317 0.08706752 0.0121684 0.07755614 `\
`#> 0.1999226 0.1882382 0.1989362 -0.02739764 -0.06026381 0.01111081 0.1960446 `\
`#> 0.05410307 -0.04318862 0.3515353 0.2625651 0.4143961 `\
`#> `\
`#> Doing end processing`\
`#> Successful trial`\
`#> Total Time: 1.506804 `\
`#> Backend Time: 1.499547`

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
`#> mu_1_1      0.044534   0.062288   0.715 -0.077549  0.166616              0.2373`\
`#> mu_2_1      0.088564   0.100814   0.878 -0.109027  0.286155              0.1899`\
`#> mu_3_1      0.068138   0.063203   1.078 -0.055738  0.192014              0.1405`\
`#> phi_1_1    -0.552131   0.207474  -2.661 -0.958772 -0.145490              0.0039`\
`#> phi_1_2     0.130305   0.179083   0.728 -0.220691  0.481301              0.2334`\
`#> phi_1_3    -0.099617   0.146191  -0.681 -0.386145  0.186912              0.2478`\
`#> phi_2_1     0.727938   0.129668   5.614  0.473793  0.982083 <0.0000000000000002`\
`#> phi_2_2    -0.518590   0.113897  -4.553 -0.741823 -0.295356 <0.0000000000000002`\
`#> phi_2_3     0.039338   0.092343   0.426 -0.141650  0.220327              0.3351`\
`#> phi_3_1    -0.303079   0.123728  -2.450 -0.545581 -0.060576              0.0072`\
`#> phi_3_2     0.585119   0.107975   5.419  0.373492  0.796747 <0.0000000000000002`\
`#> phi_3_3    -0.617348   0.088458  -6.979 -0.790722 -0.443974 <0.0000000000000002`\
`#> sigma_1_1   0.271476   0.038451   7.060  0.196114  0.346838 <0.0000000000000002`\
`#> sigma_2_1   0.023361   0.015106   1.546 -0.006246  0.052968              0.0610`\
`#> sigma_3_1  -0.071332   0.015252  -4.677 -0.101224 -0.041439 <0.0000000000000002`\
`#> sigma_2_2   0.087068   0.011881   7.328  0.063780  0.110355 <0.0000000000000002`\
`#> sigma_3_2   0.012168   0.007827   1.555 -0.003172  0.027509              0.0601`\
`#> sigma_3_3   0.077556   0.011207   6.920  0.055590  0.099522 <0.0000000000000002`\
`#> theta_1_1   0.199923   0.006032  33.142  0.188100  0.211746 <0.0000000000000002`\
`#> theta_2_2   0.188238   0.004842  38.880  0.178749  0.197727 <0.0000000000000002`\
`#> theta_3_3   0.198936   0.005078  39.174  0.188983  0.208889 <0.0000000000000002`\
`#> mu0_1_1    -0.027398   0.114812  -0.239 -0.252425  0.197630              0.4057`\
`#> mu0_2_1    -0.060264   0.140898  -0.428 -0.336419  0.215892              0.3344`\
`#> mu0_3_1     0.011111   0.151266   0.073 -0.285364  0.307586              0.4707`\
`#> sigma0_1_1  0.196045   0.082498   2.376  0.034352  0.357737              0.0088`\
`#> sigma0_2_1  0.054103   0.072965   0.741 -0.088905  0.197112              0.2292`\
`#> sigma0_3_1 -0.043189   0.076951  -0.561 -0.194010  0.107633              0.2873`\
`#> sigma0_2_2  0.351535   0.124786   2.817  0.106960  0.596111              0.0024`\
`#> sigma0_3_2  0.262565   0.110596   2.374  0.045801  0.479330              0.0088`\
`#> sigma0_3_3  0.414396   0.144565   2.867  0.131054  0.697738              0.0021`\
`#>               `\
`#> mu_1_1        `\
`#> mu_2_1        `\
`#> mu_3_1        `\
`#> phi_1_1    ** `\
`#> phi_1_2       `\
`#> phi_1_3       `\
`#> phi_2_1    ***`\
`#> phi_2_2    ***`\
`#> phi_2_3       `\
`#> phi_3_1    ** `\
`#> phi_3_2    ***`\
`#> phi_3_3    ***`\
`#> sigma_1_1  ***`\
`#> sigma_2_1  .  `\
`#> sigma_3_1  ***`\
`#> sigma_2_2  ***`\
`#> sigma_3_2  .  `\
`#> sigma_3_3  ***`\
`#> theta_1_1  ***`\
`#> theta_2_2  ***`\
`#> theta_3_3  ***`\
`#> mu0_1_1       `\
`#> mu0_2_1       `\
`#> mu0_3_1       `\
`#> sigma0_1_1 ** `\
`#> sigma0_2_1    `\
`#> sigma0_3_1    `\
`#> sigma0_2_2 ** `\
`#> sigma0_3_2 ** `\
`#> sigma0_3_3 ** `\
`#> ---`\
`#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1`\
`#> `\
`#> -2 log-likelihood value at convergence = 17077.17`\
`#> AIC = 17137.17`\
`#> BIC = 17325.99`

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
Fit attempt 0, fit=17077.1688720174, new current best! (was 17103.1203067638)
                                                                             
#> 
#>  Solution found!  Final fit=17077.169 (started at 17103.12)  (1 attempt(s): 1 valid, 0 errors)
summary(fit_mx_ssm)
#> Summary of ou 
#>  
#> free parameters:
#>          name matrix row col    Estimate   Std.Error A
#> 1     phi_1_1    phi   1   1 -0.55185652 0.217746466  
#> 2     phi_2_1    phi   2   1  0.72776246 0.132319763  
#> 3     phi_3_1    phi   3   1 -0.30322721 0.126745394  
#> 4     phi_1_2    phi   1   2  0.13012220 0.187834743  
#> 5     phi_2_2    phi   2   2 -0.51838692 0.116273739  
#> 6     phi_3_2    phi   3   2  0.58526515 0.110602165  
#> 7     phi_1_3    phi   1   3 -0.09938129 0.152586685  
#> 8     phi_2_3    phi   2   3  0.03927253 0.094075307  
#> 9     phi_3_3    phi   3   3 -0.61741612 0.090274234  
#> 10     mu_1_1     mu   1   1  0.04643501 0.062178310  
#> 11     mu_2_1     mu   2   1  0.09176435 0.100640705  
#> 12     mu_3_1     mu   3   1  0.06995438 0.063146053  
#> 13  sigma_1_1  sigma   1   1  0.27144612 0.039787809  
#> 14  sigma_2_1  sigma   2   1  0.02339182 0.015307937  
#> 15  sigma_3_1  sigma   3   1 -0.07131007 0.015436784  
#> 16  sigma_2_2  sigma   2   2  0.08704737 0.011957452  
#> 17  sigma_3_2  sigma   3   2  0.01216278 0.007877265  
#> 18  sigma_3_3  sigma   3   3  0.07754167 0.011218752  
#> 19  theta_1_1      R   1   1  0.19993401 0.006083777  
#> 20  theta_2_2      R   2   2  0.18825028 0.004846126  
#> 21  theta_3_3      R   3   3  0.19894745 0.005080452  
#> 22    mu0_1_1    mu0   1   1 -0.02752342 0.115234026  
#> 23    mu0_2_1    mu0   2   1 -0.06017416 0.141154117  
#> 24    mu0_3_1    mu0   3   1  0.01125787 0.151960951  
#> 25 sigma0_1_1 sigma0   1   1  0.19603724 0.084170703  
#> 26 sigma0_2_1 sigma0   2   1  0.05413073 0.073737865  
#> 27 sigma0_3_1 sigma0   3   1 -0.04317168 0.079105941  
#> 28 sigma0_2_2 sigma0   2   2  0.35152086 0.126117085  
#> 29 sigma0_3_2 sigma0   3   2  0.26257234 0.112070121  
#> 30 sigma0_3_3 sigma0   3   3  0.41441239 0.146080849  
#> 
#> Model Statistics: 
#>                |  Parameters  |  Degrees of Freedom  |  Fit (-2lnL units)
#>        Model:             30                  11970              17077.17
#>    Saturated:             NA                     NA                    NA
#> Independence:             NA                     NA                    NA
#> Number of observations/statistics: 4000/12000
#> 
#> Information Criteria: 
#>       |  df Penalty  |  Parameters Penalty  |  Sample-Size Adjusted
#> AIC:      -6862.831               17137.17                 17137.64
#> BIC:     -82202.605               17325.99                 17230.66
#> To get additional fit indices, see help(mxRefModels)
#> timestamp: 2026-12-14 19:54:05 
#> Wall clock time: 24.62973 secs 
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
| mu_1_1     |      0.000 |    0.045 | 0.062 |  0.045 | -0.078 |  0.167 | TRUE   |
| mu_2_1     |      0.000 |    0.089 | 0.101 |  0.089 | -0.109 |  0.286 | TRUE   |
| mu_3_1     |      0.000 |    0.068 | 0.063 |  0.068 | -0.056 |  0.192 | TRUE   |
| phi_1_1    |     -0.357 |   -0.552 | 0.207 | -0.195 | -0.959 | -0.145 | TRUE   |
| phi_1_2    |      0.000 |    0.130 | 0.179 |  0.130 | -0.221 |  0.481 | TRUE   |
| phi_1_3    |      0.000 |   -0.100 | 0.146 | -0.100 | -0.386 |  0.187 | TRUE   |
| phi_2_1    |      0.771 |    0.728 | 0.130 | -0.043 |  0.474 |  0.982 | TRUE   |
| phi_2_2    |     -0.511 |   -0.519 | 0.114 | -0.008 | -0.742 | -0.295 | TRUE   |
| phi_2_3    |      0.000 |    0.039 | 0.092 |  0.039 | -0.142 |  0.220 | TRUE   |
| phi_3_1    |     -0.450 |   -0.303 | 0.124 |  0.147 | -0.546 | -0.061 | TRUE   |
| phi_3_2    |      0.729 |    0.585 | 0.108 | -0.144 |  0.373 |  0.797 | TRUE   |
| phi_3_3    |     -0.693 |   -0.617 | 0.088 |  0.076 | -0.791 | -0.444 | TRUE   |
| sigma_1_1  |      0.245 |    0.271 | 0.038 |  0.027 |  0.196 |  0.347 | TRUE   |
| sigma_2_1  |      0.022 |    0.023 | 0.015 |  0.001 | -0.006 |  0.053 | TRUE   |
| sigma_3_1  |     -0.050 |   -0.071 | 0.015 | -0.021 | -0.101 | -0.041 | TRUE   |
| sigma_2_2  |      0.071 |    0.087 | 0.012 |  0.016 |  0.064 |  0.110 | TRUE   |
| sigma_3_2  |      0.015 |    0.012 | 0.008 | -0.003 | -0.003 |  0.028 | TRUE   |
| sigma_3_3  |      0.076 |    0.078 | 0.011 |  0.002 |  0.056 |  0.100 | TRUE   |
| theta_1_1  |      0.200 |    0.200 | 0.006 |  0.000 |  0.188 |  0.212 | TRUE   |
| theta_2_2  |      0.200 |    0.188 | 0.005 | -0.012 |  0.179 |  0.198 | FALSE  |
| theta_3_3  |      0.200 |    0.199 | 0.005 | -0.001 |  0.189 |  0.209 | TRUE   |
| mu0_1_1    |      0.000 |   -0.027 | 0.115 | -0.027 | -0.252 |  0.198 | TRUE   |
| mu0_2_1    |      0.000 |   -0.060 | 0.141 | -0.060 | -0.336 |  0.216 | TRUE   |
| mu0_3_1    |      0.000 |    0.011 | 0.151 |  0.011 | -0.285 |  0.308 | TRUE   |
| sigma0_1_1 |      0.343 |    0.196 | 0.082 | -0.146 |  0.034 |  0.358 | TRUE   |
| sigma0_2_1 |      0.330 |    0.054 | 0.073 | -0.275 | -0.089 |  0.197 | FALSE  |
| sigma0_3_1 |      0.034 |   -0.043 | 0.077 | -0.078 | -0.194 |  0.108 | TRUE   |
| sigma0_2_2 |      0.566 |    0.352 | 0.125 | -0.215 |  0.107 |  0.596 | TRUE   |
| sigma0_3_2 |      0.255 |    0.263 | 0.111 |  0.008 |  0.046 |  0.479 | TRUE   |
| sigma0_3_3 |      0.300 |    0.414 | 0.145 |  0.114 |  0.131 |  0.698 | TRUE   |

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
| mu_1_1     |      0.000 |    0.046 | 0.062 |  0.046 | -0.075 |  0.168 | TRUE   |
| mu_2_1     |      0.000 |    0.092 | 0.101 |  0.092 | -0.105 |  0.289 | TRUE   |
| mu_3_1     |      0.000 |    0.070 | 0.063 |  0.070 | -0.054 |  0.194 | TRUE   |
| phi_1_1    |     -0.357 |   -0.552 | 0.218 | -0.195 | -0.979 | -0.125 | TRUE   |
| phi_1_2    |      0.000 |    0.130 | 0.188 |  0.130 | -0.238 |  0.498 | TRUE   |
| phi_1_3    |      0.000 |   -0.099 | 0.153 | -0.099 | -0.398 |  0.200 | TRUE   |
| phi_2_1    |      0.771 |    0.728 | 0.132 | -0.043 |  0.468 |  0.987 | TRUE   |
| phi_2_2    |     -0.511 |   -0.518 | 0.116 | -0.007 | -0.746 | -0.290 | TRUE   |
| phi_2_3    |      0.000 |    0.039 | 0.094 |  0.039 | -0.145 |  0.224 | TRUE   |
| phi_3_1    |     -0.450 |   -0.303 | 0.127 |  0.147 | -0.552 | -0.055 | TRUE   |
| phi_3_2    |      0.729 |    0.585 | 0.111 | -0.144 |  0.368 |  0.802 | TRUE   |
| phi_3_3    |     -0.693 |   -0.617 | 0.090 |  0.076 | -0.794 | -0.440 | TRUE   |
| sigma_1_1  |      0.245 |    0.271 | 0.040 |  0.027 |  0.193 |  0.349 | TRUE   |
| sigma_2_1  |      0.022 |    0.023 | 0.015 |  0.001 | -0.007 |  0.053 | TRUE   |
| sigma_3_1  |     -0.050 |   -0.071 | 0.015 | -0.021 | -0.102 | -0.041 | TRUE   |
| sigma_2_2  |      0.071 |    0.087 | 0.012 |  0.016 |  0.064 |  0.110 | TRUE   |
| sigma_3_2  |      0.015 |    0.012 | 0.008 | -0.003 | -0.003 |  0.028 | TRUE   |
| sigma_3_3  |      0.076 |    0.078 | 0.011 |  0.002 |  0.056 |  0.100 | TRUE   |
| theta_1_1  |      0.200 |    0.200 | 0.006 |  0.000 |  0.188 |  0.212 | TRUE   |
| theta_2_2  |      0.200 |    0.188 | 0.005 | -0.012 |  0.179 |  0.198 | FALSE  |
| theta_3_3  |      0.200 |    0.199 | 0.005 | -0.001 |  0.189 |  0.209 | TRUE   |
| mu0_1_1    |      0.000 |   -0.028 | 0.115 | -0.028 | -0.253 |  0.198 | TRUE   |
| mu0_2_1    |      0.000 |   -0.060 | 0.141 | -0.060 | -0.337 |  0.216 | TRUE   |
| mu0_3_1    |      0.000 |    0.011 | 0.152 |  0.011 | -0.287 |  0.309 | TRUE   |
| sigma0_1_1 |      0.343 |    0.196 | 0.084 | -0.146 |  0.031 |  0.361 | TRUE   |
| sigma0_2_1 |      0.330 |    0.054 | 0.074 | -0.275 | -0.090 |  0.199 | FALSE  |
| sigma0_3_1 |      0.034 |   -0.043 | 0.079 | -0.078 | -0.198 |  0.112 | TRUE   |
| sigma0_2_2 |      0.566 |    0.352 | 0.126 | -0.215 |  0.104 |  0.599 | TRUE   |
| sigma0_3_2 |      0.255 |    0.263 | 0.112 |  0.008 |  0.043 |  0.482 | TRUE   |
| sigma0_3_3 |      0.300 |    0.414 | 0.146 |  0.114 |  0.128 |  0.701 | TRUE   |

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
`#> Original fitted parameters:  0.04643501 0.09176435 0.06995438 -0.5518565 `\
`#> 0.1301222 -0.09938129 0.7277625 -0.5183869 0.03927253 -0.3032272 0.5852651 `\
`#> -0.6174161 -1.303992 0.08617482 -0.2627043 -2.464733 0.2153072 -2.902854 `\
`#> -1.609768 -1.669983 -1.614715 -0.02752342 -0.06017416 0.01125787 -1.629451 `\
`#> 0.2761247 -0.2202218 -1.088937 0.8155505 -1.709026 `\
`#> `\
`#> Transformed fitted parameters:  0.04643501 0.09176435 0.06995438 -0.5518565 `\
`#> 0.1301222 -0.09938129 0.7277625 -0.5183869 0.03927253 -0.3032272 0.5852651 `\
`#> -0.6174161 0.2714461 0.02339182 -0.07131007 0.08704737 0.01216278 0.07754167 `\
`#> 0.199934 0.1882503 0.1989474 -0.02752342 -0.06017416 0.01125787 0.1960372 `\
`#> 0.05413073 -0.04317168 0.3515209 0.2625723 0.4144124 `\
`#> `\
`#> Doing end processing`\
`#> Successful trial`\
`#> Warning: Some parameters were left at their starting values.`\
`#> Model might not be identified, need bounds, or need different starting values.`\
`#> Parameters that were unmoved: mu_1_1, mu_2_1, mu_3_1, phi_1_1, phi_1_2, phi_1_3, phi_2_1, phi_2_2, phi_2_3, phi_3_1, phi_3_2, phi_3_3, sigma_1_1, sigma_2_1, sigma_3_1, sigma_2_2, sigma_3_2, sigma_3_3, theta_1_1, theta_2_2, theta_3_3, mu0_1_1, mu0_2_1, mu0_3_1, sigma0_1_1, sigma0_2_1, sigma0_3_1, sigma0_2_2, sigma0_3_2, sigma0_3_3`\
`#> Total Time: 57.06335 `\
`#> Backend Time: 56.65253`\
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
| mu_1_1     |      0.000 |  0.046 |        0.046 |
| mu_2_1     |      0.000 |  0.092 |        0.092 |
| mu_3_1     |      0.000 |  0.070 |        0.070 |
| phi_1_1    |     -0.357 | -0.552 |       -0.552 |
| phi_1_2    |      0.000 |  0.130 |        0.130 |
| phi_1_3    |      0.000 | -0.099 |       -0.099 |
| phi_2_1    |      0.771 |  0.728 |        0.728 |
| phi_2_2    |     -0.511 | -0.518 |       -0.518 |
| phi_2_3    |      0.000 |  0.039 |        0.039 |
| phi_3_1    |     -0.450 | -0.303 |       -0.303 |
| phi_3_2    |      0.729 |  0.585 |        0.585 |
| phi_3_3    |     -0.693 | -0.617 |       -0.617 |
| sigma_1_1  |      0.245 |  0.271 |        0.271 |
| sigma_2_1  |      0.022 |  0.023 |        0.023 |
| sigma_3_1  |     -0.050 | -0.071 |       -0.071 |
| sigma_2_2  |      0.071 |  0.087 |        0.087 |
| sigma_3_2  |      0.015 |  0.012 |        0.012 |
| sigma_3_3  |      0.076 |  0.078 |        0.078 |
| theta_1_1  |      0.200 |  0.200 |        0.200 |
| theta_2_2  |      0.200 |  0.188 |        0.188 |
| theta_3_3  |      0.200 |  0.199 |        0.199 |
| mu0_1_1    |      0.000 | -0.028 |       -0.028 |
| mu0_2_1    |      0.000 | -0.060 |       -0.060 |
| mu0_3_1    |      0.000 |  0.011 |        0.011 |
| sigma0_1_1 |      0.343 |  0.196 |        0.196 |
| sigma0_2_1 |      0.330 |  0.054 |        0.054 |
| sigma0_3_1 |      0.034 | -0.043 |       -0.043 |
| sigma0_2_2 |      0.566 |  0.352 |        0.352 |
| sigma0_3_2 |      0.255 |  0.263 |        0.263 |
| sigma0_3_3 |      0.300 |  0.414 |        0.414 |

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
