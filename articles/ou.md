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

Let t = 1000 be the number of time points and n = 100 be the number of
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
`#> [1] 100`\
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
`#>        id              time             y1                  y2           `\
`#>  Min.   :  1.00   Min.   : 0.00   Min.   :-3.387237   Min.   :-3.561919  `\
`#>  1st Qu.: 25.75   1st Qu.:24.98   1st Qu.:-0.497505   1st Qu.:-0.593119  `\
`#>  Median : 50.50   Median :49.95   Median : 0.002308   Median : 0.002867  `\
`#>  Mean   : 50.50   Mean   :49.95   Mean   : 0.002420   Mean   : 0.001311  `\
`#>  3rd Qu.: 75.25   3rd Qu.:74.92   3rd Qu.: 0.507538   3rd Qu.: 0.600379  `\
`#>  Max.   :100.00   Max.   :99.90   Max.   : 3.381345   Max.   : 3.415473  `\
`#>        y3            `\
`#>  Min.   :-2.9091510  `\
`#>  1st Qu.:-0.4779403  `\
`#>  Median : 0.0006008  `\
`#>  Mean   : 0.0019631  `\
`#>  3rd Qu.: 0.4815267  `\
`#>  Max.   : 3.0074722`\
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
`#> Original fitted parameters:  -0.001488392 -0.003478036 0.001457502 -0.3876941 `\
`#> 0.04972917 -0.05068155 0.7575192 -0.5020972 -0.00100339 -0.4483663 0.7166069 `\
`#> -0.6816387 -1.397824 0.08915837 -0.2066155 -2.670695 0.2873722 -2.880187 `\
`#> -1.615788 -1.611792 -1.602986 0.01193942 -0.03516397 -0.02023856 -1.022996 `\
`#> 0.9898702 0.195123 -1.492937 0.8763007 -2.109161 `\
`#> `\
`#> Transformed fitted parameters:  -0.001488392 -0.003478036 0.001457502 `\
`#> -0.3876941 0.04972917 -0.05068155 0.7575192 -0.5020972 -0.00100339 -0.4483663 `\
`#> 0.7166069 -0.6816387 0.2471341 0.02203407 -0.05106173 0.07116866 0.01533477 `\
`#> 0.07238948 0.1987341 0.1995297 0.2012945 0.01193942 -0.03516397 -0.02023856 `\
`#> 0.3595163 0.3558745 0.07014991 0.5769813 0.2663544 0.3075844 `\
`#> `\
`#> Doing end processing`\
`#> Successful trial`\
`#> Total Time: 38.14166 `\
`#> Backend Time: 38.13434`

\
`# keep the dynr model for the refit in All Methods`\
`dynr_model`` ``<-`` ``model`

#### Summary

The summary lists each estimate with its standard error, t value,
confidence interval, and p value.

\
[`summary`](https://rdrr.io/r/base/summary.html)`(``results``)`\
`#> Coefficients:`\
`#>              Estimate Std. Error t value   ci.lower   ci.upper`\
`#> mu_1_1     -0.0014884  0.0142735  -0.104 -0.0294640  0.0264872`\
`#> mu_2_1     -0.0034780  0.0229132  -0.152 -0.0483871  0.0414310`\
`#> mu_3_1      0.0014575  0.0145722   0.100 -0.0271036  0.0300186`\
`#> phi_1_1    -0.3876941  0.0360227 -10.763 -0.4582972 -0.3170910`\
`#> phi_1_2     0.0497292  0.0314708   1.580 -0.0119524  0.1114108`\
`#> phi_1_3    -0.0506815  0.0242368  -2.091 -0.0981849 -0.0031782`\
`#> phi_2_1     0.7575192  0.0227030  33.366  0.7130222  0.8020163`\
`#> phi_2_2    -0.5020972  0.0200018 -25.103 -0.5413000 -0.4628945`\
`#> phi_2_3    -0.0010034  0.0152643  -0.066 -0.0309209  0.0289141`\
`#> phi_3_1    -0.4483663  0.0240315 -18.657 -0.4954673 -0.4012654`\
`#> phi_3_2     0.7166069  0.0212464  33.728  0.6749649  0.7582490`\
`#> phi_3_3    -0.6816387  0.0163268 -41.750 -0.7136386 -0.6496388`\
`#> sigma_1_1   0.2471341  0.0066899  36.941  0.2340221  0.2602461`\
`#> sigma_2_1   0.0220341  0.0026372   8.355  0.0168652  0.0272029`\
`#> sigma_3_1  -0.0510617  0.0027715 -18.424 -0.0564937 -0.0456298`\
`#> sigma_2_2   0.0711687  0.0019215  37.039  0.0674026  0.0749347`\
`#> sigma_3_2   0.0153348  0.0013606  11.270  0.0126680  0.0180016`\
`#> sigma_3_3   0.0723895  0.0020818  34.772  0.0683091  0.0764698`\
`#> theta_1_1   0.1987341  0.0011618 171.064  0.1964571  0.2010111`\
`#> theta_2_2   0.1995297  0.0009992 199.686  0.1975712  0.2014881`\
`#> theta_3_3   0.2012945  0.0010148 198.367  0.1993056  0.2032834`\
`#> mu0_1_1     0.0119394  0.0684115   0.175 -0.1221447  0.1460235`\
`#> mu0_2_1    -0.0351640  0.0851694  -0.413 -0.2020930  0.1317650`\
`#> mu0_3_1    -0.0202386  0.0616104  -0.328 -0.1409926  0.1005155`\
`#> sigma0_1_1  0.3595163  0.0529374   6.791  0.2557609  0.4632717`\
`#> sigma0_2_1  0.3558745  0.0629130   5.657  0.2325673  0.4791816`\
`#> sigma0_3_1  0.0701499  0.0419315   1.673 -0.0120343  0.1523342`\
`#> sigma0_2_2  0.5769813  0.0949480   6.077  0.3908865  0.7630760`\
`#> sigma0_3_2  0.2663544  0.0574009   4.640  0.1538506  0.3788581`\
`#> sigma0_3_3  0.3075844  0.0550118   5.591  0.1997632  0.4154055`\
`#>                       Pr(>|t|)    `\
`#> mu_1_1                  0.4585    `\
`#> mu_2_1                  0.4397    `\
`#> mu_3_1                  0.4602    `\
`#> phi_1_1    <0.0000000000000002 ***`\
`#> phi_1_2                 0.0570 .  `\
`#> phi_1_3                 0.0183 *  `\
`#> phi_2_1    <0.0000000000000002 ***`\
`#> phi_2_2    <0.0000000000000002 ***`\
`#> phi_2_3                 0.4738    `\
`#> phi_3_1    <0.0000000000000002 ***`\
`#> phi_3_2    <0.0000000000000002 ***`\
`#> phi_3_3    <0.0000000000000002 ***`\
`#> sigma_1_1  <0.0000000000000002 ***`\
`#> sigma_2_1  <0.0000000000000002 ***`\
`#> sigma_3_1  <0.0000000000000002 ***`\
`#> sigma_2_2  <0.0000000000000002 ***`\
`#> sigma_3_2  <0.0000000000000002 ***`\
`#> sigma_3_3  <0.0000000000000002 ***`\
`#> theta_1_1  <0.0000000000000002 ***`\
`#> theta_2_2  <0.0000000000000002 ***`\
`#> theta_3_3  <0.0000000000000002 ***`\
`#> mu0_1_1                 0.4307    `\
`#> mu0_2_1                 0.3399    `\
`#> mu0_3_1                 0.3713    `\
`#> sigma0_1_1 <0.0000000000000002 ***`\
`#> sigma0_2_1 <0.0000000000000002 ***`\
`#> sigma0_3_1              0.0472 *  `\
`#> sigma0_2_2 <0.0000000000000002 ***`\
`#> sigma0_3_2 <0.0000000000000002 ***`\
`#> sigma0_3_3 <0.0000000000000002 ***`\
`#> ---`\
`#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1`\
`#> `\
`#> -2 log-likelihood value at convergence = 429162.30`\
`#> AIC = 429222.30`\
`#> BIC = 429507.68`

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
Fit attempt 0, fit=429162.257745944, new current best! (was 429184.902237525)
                                                                             
#> 
#>  Solution found!  Final fit=429162.26 (started at 429184.9)  (1 attempt(s): 1 valid, 0 errors)
summary(fit_mx_ssm)
#> Summary of ou 
#>  
#> free parameters:
#>          name matrix row col      Estimate   Std.Error A
#> 1     phi_1_1    phi   1   1 -0.3876142605 0.041359372  
#> 2     phi_2_1    phi   2   1  0.7564797843 0.024780117  
#> 3     phi_3_1    phi   3   1 -0.4493657333 0.025775438  
#> 4     phi_1_2    phi   1   2  0.0496573275 0.036159327  
#> 5     phi_2_2    phi   2   2 -0.5011723414 0.021887920  
#> 6     phi_3_2    phi   3   2  0.7174890323 0.022772909  
#> 7     phi_1_3    phi   1   3 -0.0504219165 0.027355636  
#> 8     phi_2_3    phi   2   3 -0.0015903325 0.016553581  
#> 9     phi_3_3    phi   3   3 -0.6823026711 0.017343411  
#> 10     mu_1_1     mu   1   1  0.0008306252 0.014149548  
#> 11     mu_2_1     mu   2   1  0.0002917748 0.022686541  
#> 12     mu_3_1     mu   3   1  0.0036714672 0.014414333  
#> 13  sigma_1_1  sigma   1   1  0.2471544049 0.007338204  
#> 14  sigma_2_1  sigma   2   1  0.0221096640 0.002750540  
#> 15  sigma_3_1  sigma   3   1 -0.0510023579 0.002891402  
#> 16  sigma_2_2  sigma   2   2  0.0711179384 0.001960703  
#> 17  sigma_3_2  sigma   3   2  0.0153221844 0.001391143  
#> 18  sigma_3_3  sigma   3   3  0.0723817346 0.002097984  
#> 19  theta_1_1      R   1   1  0.1987425564 0.001186163  
#> 20  theta_2_2      R   2   2  0.1995466169 0.001002346  
#> 21  theta_3_3      R   3   3  0.2012982670 0.001016364  
#> 22    mu0_1_1    mu0   1   1  0.0116946212 0.065102112  
#> 23    mu0_2_1    mu0   2   1 -0.0329125752 0.078710954  
#> 24    mu0_3_1    mu0   3   1 -0.0176159146 0.059644350  
#> 25 sigma0_1_1 sigma0   1   1  0.3589130187 0.059972722  
#> 26 sigma0_2_1 sigma0   2   1  0.3546565368 0.062044677  
#> 27 sigma0_3_1 sigma0   3   1  0.0705331543 0.039387315  
#> 28 sigma0_2_2 sigma0   2   2  0.5741281112 0.087470560  
#> 29 sigma0_3_2 sigma0   3   2  0.2649872945 0.053604405  
#> 30 sigma0_3_3 sigma0   3   3  0.3071755257 0.050226426  
#> 
#> Model Statistics: 
#>                |  Parameters  |  Degrees of Freedom  |  Fit (-2lnL units)
#>        Model:             30                 299970              429162.3
#>    Saturated:             NA                     NA                    NA
#> Independence:             NA                     NA                    NA
#> Number of observations/statistics: 100000/300000
#> 
#> Information Criteria: 
#>       |  df Penalty  |  Parameters Penalty  |  Sample-Size Adjusted
#> AIC:      -170777.7               429222.3                 429222.3
#> BIC:     -3024370.0               429507.6                 429412.3
#> To get additional fit indices, see help(mxRefModels)
#> timestamp: 2026-12-06 08:44:51 
#> Wall clock time: 633.6195 secs 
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
| mu_1_1     |      0.000 |   -0.001 | 0.014 | -0.001 | -0.029 |  0.026 | TRUE   |
| mu_2_1     |      0.000 |   -0.003 | 0.023 | -0.003 | -0.048 |  0.041 | TRUE   |
| mu_3_1     |      0.000 |    0.001 | 0.015 |  0.001 | -0.027 |  0.030 | TRUE   |
| phi_1_1    |     -0.357 |   -0.388 | 0.036 | -0.031 | -0.458 | -0.317 | TRUE   |
| phi_1_2    |      0.000 |    0.050 | 0.031 |  0.050 | -0.012 |  0.111 | TRUE   |
| phi_1_3    |      0.000 |   -0.051 | 0.024 | -0.051 | -0.098 | -0.003 | FALSE  |
| phi_2_1    |      0.771 |    0.758 | 0.023 | -0.013 |  0.713 |  0.802 | TRUE   |
| phi_2_2    |     -0.511 |   -0.502 | 0.020 |  0.009 | -0.541 | -0.463 | TRUE   |
| phi_2_3    |      0.000 |   -0.001 | 0.015 | -0.001 | -0.031 |  0.029 | TRUE   |
| phi_3_1    |     -0.450 |   -0.448 | 0.024 |  0.002 | -0.495 | -0.401 | TRUE   |
| phi_3_2    |      0.729 |    0.717 | 0.021 | -0.012 |  0.675 |  0.758 | TRUE   |
| phi_3_3    |     -0.693 |   -0.682 | 0.016 |  0.011 | -0.714 | -0.650 | TRUE   |
| sigma_1_1  |      0.245 |    0.247 | 0.007 |  0.003 |  0.234 |  0.260 | TRUE   |
| sigma_2_1  |      0.022 |    0.022 | 0.003 |  0.000 |  0.017 |  0.027 | TRUE   |
| sigma_3_1  |     -0.050 |   -0.051 | 0.003 | -0.001 | -0.056 | -0.046 | TRUE   |
| sigma_2_2  |      0.071 |    0.071 | 0.002 |  0.000 |  0.067 |  0.075 | TRUE   |
| sigma_3_2  |      0.015 |    0.015 | 0.001 |  0.000 |  0.013 |  0.018 | TRUE   |
| sigma_3_3  |      0.076 |    0.072 | 0.002 | -0.003 |  0.068 |  0.076 | TRUE   |
| theta_1_1  |      0.200 |    0.199 | 0.001 | -0.001 |  0.196 |  0.201 | TRUE   |
| theta_2_2  |      0.200 |    0.200 | 0.001 |  0.000 |  0.198 |  0.201 | TRUE   |
| theta_3_3  |      0.200 |    0.201 | 0.001 |  0.001 |  0.199 |  0.203 | TRUE   |
| mu0_1_1    |      0.000 |    0.012 | 0.068 |  0.012 | -0.122 |  0.146 | TRUE   |
| mu0_2_1    |      0.000 |   -0.035 | 0.085 | -0.035 | -0.202 |  0.132 | TRUE   |
| mu0_3_1    |      0.000 |   -0.020 | 0.062 | -0.020 | -0.141 |  0.101 | TRUE   |
| sigma0_1_1 |      0.343 |    0.360 | 0.053 |  0.017 |  0.256 |  0.463 | TRUE   |
| sigma0_2_1 |      0.330 |    0.356 | 0.063 |  0.026 |  0.233 |  0.479 | TRUE   |
| sigma0_3_1 |      0.034 |    0.070 | 0.042 |  0.036 | -0.012 |  0.152 | TRUE   |
| sigma0_2_2 |      0.566 |    0.577 | 0.095 |  0.011 |  0.391 |  0.763 | TRUE   |
| sigma0_3_2 |      0.255 |    0.266 | 0.057 |  0.012 |  0.154 |  0.379 | TRUE   |
| sigma0_3_3 |      0.300 |    0.308 | 0.055 |  0.008 |  0.200 |  0.415 | TRUE   |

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
| mu_1_1     |      0.000 |    0.001 | 0.014 |  0.001 | -0.027 |  0.029 | TRUE   |
| mu_2_1     |      0.000 |    0.000 | 0.023 |  0.000 | -0.044 |  0.045 | TRUE   |
| mu_3_1     |      0.000 |    0.004 | 0.014 |  0.004 | -0.025 |  0.032 | TRUE   |
| phi_1_1    |     -0.357 |   -0.388 | 0.041 | -0.031 | -0.469 | -0.307 | TRUE   |
| phi_1_2    |      0.000 |    0.050 | 0.036 |  0.050 | -0.021 |  0.121 | TRUE   |
| phi_1_3    |      0.000 |   -0.050 | 0.027 | -0.050 | -0.104 |  0.003 | TRUE   |
| phi_2_1    |      0.771 |    0.756 | 0.025 | -0.015 |  0.708 |  0.805 | TRUE   |
| phi_2_2    |     -0.511 |   -0.501 | 0.022 |  0.010 | -0.544 | -0.458 | TRUE   |
| phi_2_3    |      0.000 |   -0.002 | 0.017 | -0.002 | -0.034 |  0.031 | TRUE   |
| phi_3_1    |     -0.450 |   -0.449 | 0.026 |  0.001 | -0.500 | -0.399 | TRUE   |
| phi_3_2    |      0.729 |    0.717 | 0.023 | -0.012 |  0.673 |  0.762 | TRUE   |
| phi_3_3    |     -0.693 |   -0.682 | 0.017 |  0.011 | -0.716 | -0.648 | TRUE   |
| sigma_1_1  |      0.245 |    0.247 | 0.007 |  0.003 |  0.233 |  0.262 | TRUE   |
| sigma_2_1  |      0.022 |    0.022 | 0.003 |  0.000 |  0.017 |  0.028 | TRUE   |
| sigma_3_1  |     -0.050 |   -0.051 | 0.003 | -0.001 | -0.057 | -0.045 | TRUE   |
| sigma_2_2  |      0.071 |    0.071 | 0.002 |  0.000 |  0.067 |  0.075 | TRUE   |
| sigma_3_2  |      0.015 |    0.015 | 0.001 |  0.000 |  0.013 |  0.018 | TRUE   |
| sigma_3_3  |      0.076 |    0.072 | 0.002 | -0.003 |  0.068 |  0.076 | TRUE   |
| theta_1_1  |      0.200 |    0.199 | 0.001 | -0.001 |  0.196 |  0.201 | TRUE   |
| theta_2_2  |      0.200 |    0.200 | 0.001 |  0.000 |  0.198 |  0.202 | TRUE   |
| theta_3_3  |      0.200 |    0.201 | 0.001 |  0.001 |  0.199 |  0.203 | TRUE   |
| mu0_1_1    |      0.000 |    0.012 | 0.065 |  0.012 | -0.116 |  0.139 | TRUE   |
| mu0_2_1    |      0.000 |   -0.033 | 0.079 | -0.033 | -0.187 |  0.121 | TRUE   |
| mu0_3_1    |      0.000 |   -0.018 | 0.060 | -0.018 | -0.135 |  0.099 | TRUE   |
| sigma0_1_1 |      0.343 |    0.359 | 0.060 |  0.016 |  0.241 |  0.476 | TRUE   |
| sigma0_2_1 |      0.330 |    0.355 | 0.062 |  0.025 |  0.233 |  0.476 | TRUE   |
| sigma0_3_1 |      0.034 |    0.071 | 0.039 |  0.036 | -0.007 |  0.148 | TRUE   |
| sigma0_2_2 |      0.566 |    0.574 | 0.087 |  0.008 |  0.403 |  0.746 | TRUE   |
| sigma0_3_2 |      0.255 |    0.265 | 0.054 |  0.010 |  0.160 |  0.370 | TRUE   |
| sigma0_3_3 |      0.300 |    0.307 | 0.050 |  0.007 |  0.209 |  0.406 | TRUE   |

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
`#> Original fitted parameters:  0.0008306252 0.0002917748 0.003671467 -0.3876143 `\
`#> 0.04965733 -0.05042192 0.7564798 -0.5011723 -0.001590333 -0.4493657 0.717489 `\
`#> -0.6823027 -1.397742 0.08945689 -0.2063583 -2.671621 0.2876002 -2.87994 `\
`#> -1.615745 -1.611707 -1.602968 0.01169462 -0.03291258 -0.01761591 -1.024675 `\
`#> 0.9881406 0.1965188 -1.49755 0.8730898 -2.097132 `\
`#> `\
`#> Transformed fitted parameters:  0.0008306252 0.0002917748 0.003671467 `\
`#> -0.3876143 0.04965733 -0.05042192 0.7564798 -0.5011723 -0.001590333 -0.4493657 `\
`#> 0.717489 -0.6823027 0.2471544 0.02210966 -0.05100236 0.07111794 0.01532218 `\
`#> 0.07238173 0.1987426 0.1995466 0.2012983 0.01169462 -0.03291258 -0.01761591 `\
`#> 0.358913 0.3546565 0.07053315 0.5741281 0.2649873 0.3071755 `\
`#> `\
`#> Doing end processing`\
`#> Successful trial`\
`#> Warning: Some parameters were left at their starting values.`\
`#> Model might not be identified, need bounds, or need different starting values.`\
`#> Parameters that were unmoved: mu_1_1, mu_2_1, mu_3_1, phi_1_1, phi_1_2, phi_1_3, phi_2_1, phi_2_2, phi_2_3, phi_3_1, phi_3_2, phi_3_3, sigma_1_1, sigma_2_1, sigma_3_1, sigma_2_2, sigma_3_2, sigma_3_3, theta_1_1, theta_2_2, theta_3_3, mu0_1_1, mu0_2_1, mu0_3_1, sigma0_1_1, sigma0_2_1, sigma0_3_1, sigma0_2_2, sigma0_3_2, sigma0_3_3`\
`#> Total Time: 23.76952 `\
`#> Backend Time: 23.76278`\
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
| mu_1_1     |      0.000 |  0.001 |        0.001 |
| mu_2_1     |      0.000 |  0.000 |        0.000 |
| mu_3_1     |      0.000 |  0.004 |        0.004 |
| phi_1_1    |     -0.357 | -0.388 |       -0.388 |
| phi_1_2    |      0.000 |  0.050 |        0.050 |
| phi_1_3    |      0.000 | -0.050 |       -0.050 |
| phi_2_1    |      0.771 |  0.756 |        0.756 |
| phi_2_2    |     -0.511 | -0.501 |       -0.501 |
| phi_2_3    |      0.000 | -0.002 |       -0.002 |
| phi_3_1    |     -0.450 | -0.449 |       -0.449 |
| phi_3_2    |      0.729 |  0.717 |        0.717 |
| phi_3_3    |     -0.693 | -0.682 |       -0.682 |
| sigma_1_1  |      0.245 |  0.247 |        0.247 |
| sigma_2_1  |      0.022 |  0.022 |        0.022 |
| sigma_3_1  |     -0.050 | -0.051 |       -0.051 |
| sigma_2_2  |      0.071 |  0.071 |        0.071 |
| sigma_3_2  |      0.015 |  0.015 |        0.015 |
| sigma_3_3  |      0.076 |  0.072 |        0.072 |
| theta_1_1  |      0.200 |  0.199 |        0.199 |
| theta_2_2  |      0.200 |  0.200 |        0.200 |
| theta_3_3  |      0.200 |  0.201 |        0.201 |
| mu0_1_1    |      0.000 |  0.012 |        0.012 |
| mu0_2_1    |      0.000 | -0.033 |       -0.033 |
| mu0_3_1    |      0.000 | -0.018 |       -0.018 |
| sigma0_1_1 |      0.343 |  0.359 |        0.359 |
| sigma0_2_1 |      0.330 |  0.355 |        0.355 |
| sigma0_3_1 |      0.034 |  0.071 |        0.071 |
| sigma0_2_2 |      0.566 |  0.574 |        0.574 |
| sigma0_3_2 |      0.255 |  0.265 |        0.265 |
| sigma0_3_3 |      0.300 |  0.307 |        0.307 |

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
