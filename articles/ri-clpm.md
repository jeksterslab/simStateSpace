# The Random Intercept Cross-Lagged Panel Model

## Overview

The random intercept cross-lagged panel model (RI-CLPM) studies how two
variables measured on the same individuals over several occasions relate
to each other over time, for example, self-esteem and depression
measured once a year (Hamaker et al., 2015). Each individual has a
stable level on each variable, called a trait, and fluctuates around it
from occasion to occasion. The model separates the two: the traits
describe stable differences between individuals, and the cross-lagged
effects describe how a fluctuation in one variable is followed by a
fluctuation in the other at the next occasion, within the same
individual. The traditional cross-lagged panel model (CLPM) has no
traits, so it mixes the two kinds of differences; it is the VAR model in
the vignette on vector autoregressive models, fitted to panel data.

The RI-CLPM is usually fitted as a structural equation model (SEM)
(Mulder & Hamaker, 2021). It can also be written as a state space model:
the traits are latent states that never change, and the within-person
components are latent states that follow a vector autoregressive
process.

This tutorial does three things:

1.  It writes the RI-CLPM as a state space model.
2.  It simulates data from the model with
    [`SimSSMFixed()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMFixed.md).
3.  It fits the model to the simulated data as a state space model with
    `dynr` and `OpenMx` and as a structural equation model (SEM) with
    `lavaan` and `OpenMx`, and compares every set of estimates with the
    values used to simulate the data.

No prior knowledge of state space models is needed.

## Model

The measurement model is given by \left( \begin{array}{c} Y\_{1\_{i, t}}
\\\\ Y\_{2\_{i, t}} \\\\ \end{array} \right) = \left(
\begin{array}{cccc} 1 & 0 & 1 & 0 \\\\ 0 & 1 & 0 & 1 \\\\ \end{array}
\right) \left( \begin{array}{c} \eta\_{1\_{i, t}} \\\\ \eta\_{2\_{i, t}}
\\\\ \eta\_{3\_{i, t}} \\\\ \eta\_{4\_{i, t}} \\\\ \end{array} \right)
where Y\_{1\_{i, t}} and Y\_{2\_{i, t}} are the two observed variables
at time t and individual i, \eta\_{1\_{i, t}} and \eta\_{2\_{i, t}} are
the traits of the two variables, and \eta\_{3\_{i, t}} and \eta\_{4\_{i,
t}} are their within-person components.

In words, each observed score is the individual’s trait plus the
individual’s deviation from it on that occasion. As in most applications
of the RI-CLPM, there is no measurement error.

The dynamic structure is given by \begin{gathered} \left(
\begin{array}{c} \eta\_{1\_{i, t}} \\\\ \eta\_{2\_{i, t}} \\\\
\eta\_{3\_{i, t}} \\\\ \eta\_{4\_{i, t}} \\\\ \end{array} \right) =
\left( \begin{array}{cccc} 1 & 0 & 0 & 0 \\\\ 0 & 1 & 0 & 0 \\\\ 0 & 0 &
\beta\_{33} & \beta\_{34} \\\\ 0 & 0 & \beta\_{43} & \beta\_{44} \\\\
\end{array} \right) \left( \begin{array}{c} \eta\_{1\_{i, t - 1}} \\\\
\eta\_{2\_{i, t - 1}} \\\\ \eta\_{3\_{i, t - 1}} \\\\ \eta\_{4\_{i, t -
1}} \\\\ \end{array} \right) + \left( \begin{array}{c} 0 \\\\ 0 \\\\
\zeta\_{3\_{i, t}} \\\\ \zeta\_{4\_{i, t}} \\\\ \end{array} \right),
\\\\\[1ex\] \mathrm{with} \quad \left( \begin{array}{c} \zeta\_{3\_{i,
t}} \\\\ \zeta\_{4\_{i, t}} \\\\ \end{array} \right) \sim \mathcal{N}
\left( \boldsymbol{0}, \left( \begin{array}{cc} \psi\_{33} & \psi\_{34}
\\\\ \psi\_{43} & \psi\_{44} \\\\ \end{array} \right) \right) .
\end{gathered}

In words, the traits stay the same over time: the first two rows have a
1 on the diagonal and no process noise. The within-person components
follow a vector autoregressive process. \beta\_{33} and \beta\_{44} are
the autoregressive effects: how much of an individual’s deviation from
the trait carries over to the next occasion. \beta\_{34} and \beta\_{43}
are the cross-lagged effects: \beta\_{34} is the effect of a deviation
in the second variable on the deviation in the first variable at the
next occasion, and \beta\_{43} the reverse. \psi\_{33}, \psi\_{44}, and
\psi\_{34} are the variances and covariance of the new, unpredictable
part of the deviations on each occasion.

The initial condition is given by \boldsymbol{\eta}\_{i, 0} \sim
\mathcal{N} \left( \boldsymbol{\mu}\_{0}, \boldsymbol{\Sigma}\_{0}
\right)

\boldsymbol{\mu}\_{0} = \left( \begin{array}{c} \mu\_{1} \\\\ \mu\_{2}
\\\\ 0 \\\\ 0 \\\\ \end{array} \right) \quad \mathrm{and,} \quad
\boldsymbol{\Sigma}\_{0} = \left( \begin{array}{cccc} \sigma\_{11} &
\sigma\_{12} & 0 & 0 \\\\ \sigma\_{21} & \sigma\_{22} & 0 & 0 \\\\ 0 & 0
& \sigma\_{33} & \sigma\_{34} \\\\ 0 & 0 & \sigma\_{43} & \sigma\_{44}
\\\\ \end{array} \right) .

Here, \mu\_{1} and \mu\_{2} are the average traits, \sigma\_{11},
\sigma\_{22}, and \sigma\_{12} are how much individuals differ in their
traits and how the two traits covary, for example, positive if
individuals with higher self-esteem also tend to have higher well-being.
The within-person components have mean zero, because they are deviations
from the traits, and are uncorrelated with the traits. \sigma\_{33},
\sigma\_{44}, and \sigma\_{34} are their variances and covariance at the
first occasion.

### Diagrams

![Path diagram of the RI-CLPM.](fig-vignettes-ri-clpm-path.png)

Path diagram of the RI-CLPM.

The RI-CLPM as a path diagram, for the first three occasions (t = 0, 1,
2). Squares are observed variables and circles are latent variables. The
traits \eta\_{1} and \eta\_{2} load on every occasion with a loading of
1, have means (the arrows from the triangles (the constant 1)) and
variances \sigma\_{11} and \sigma\_{22}, and covary (\sigma\_{12}). The
within-person components \eta\_{3} and \eta\_{4} carry the dynamics: the
horizontal arrows are the autoregressive effects and the diagonal arrows
the cross-lagged effects. \zeta\_{3} and \zeta\_{4} are the new parts of
the deviations on each occasion, with variances \psi\_{33} and
\psi\_{44} and covariance \psi\_{34}; \sigma\_{33}, \sigma\_{44}, and
\sigma\_{34} are the variances and covariance of the within-person
components at t = 0. A loop on a variable is its variance and a curved
two-headed arrow a covariance.

![State space form of the RI-CLPM.](fig-vignettes-ri-clpm-ssm.png)

State space form of the RI-CLPM.

The same model in state space form, for the first three occasions, with
every element of the state drawn. The traits are states with a
transition of 1 and no process noise, so they keep their values over
time: \eta\_{1, t} = \eta\_{1} and \eta\_{2, t} = \eta\_{2} for all t.
Each observed variable Y\_{j, t} is its trait plus its within-person
component, both with a loading of 1. The within-person components
\eta\_{3, t} and \eta\_{4, t} carry the dynamics and receive the process
noise \zeta\_{3, t} and \zeta\_{4, t} from t = 1 on. At t = 0, the
initial condition \boldsymbol{\eta}\_{0} \sim \mathcal{N} \left(
\boldsymbol{\mu}\_{0}, \boldsymbol{\Sigma}\_{0} \right) gives the trait
means (the arrows from the triangles (the constant 1)) and the variances
and covariances at t = 0: the traits and the within-person components do
not covary. In matrix form, all the latent variables at one occasion
form the state vector \boldsymbol{\eta}\_{t}, and all the observed
variables form \boldsymbol{y}\_{t}: \boldsymbol{\beta} carries the state
from one occasion to the next, \boldsymbol{\Lambda} maps the state to
the observed variables, and \boldsymbol{\Psi} is the covariance matrix
of the process noise \boldsymbol{\zeta}\_{t}.
[`SimSSMFixed()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMFixed.md)
takes `beta`, `lambda`, `mu0`, and the Cholesky factors of
\boldsymbol{\Psi} and \boldsymbol{\Sigma}\_{0} (`psi_l` and `sigma0_l`);
`theta_l` is a matrix of zeros.

## Data Generation

### Notation

Let t = 5 be the number of time points and n = 2000 be the number of
individuals.

Let the traits have the means and the covariance matrix

\left( \begin{array}{c} \mu\_{1} \\\\ \mu\_{2} \\\\ \end{array} \right)
= \left( \begin{array}{c} 3 \\\\ 2 \\\\ \end{array} \right) \quad
\mathrm{and,} \quad \left( \begin{array}{cc} \sigma\_{11} & \sigma\_{12}
\\\\ \sigma\_{21} & \sigma\_{22} \\\\ \end{array} \right) = \left(
\begin{array}{cc} 1 & 0.5 \\\\ 0.5 & 1 \\\\ \end{array} \right) .

Let the autoregressive and cross-lagged effects and the process noise
covariance matrix be

\left( \begin{array}{cc} \beta\_{33} & \beta\_{34} \\\\ \beta\_{43} &
\beta\_{44} \\\\ \end{array} \right) = \left( \begin{array}{cc} 0.5 &
0.15 \\\\ 0.1 & 0.4 \\\\ \end{array} \right) \quad \mathrm{and,} \quad
\left( \begin{array}{cc} \psi\_{33} & \psi\_{34} \\\\ \psi\_{43} &
\psi\_{44} \\\\ \end{array} \right) = \left( \begin{array}{cc} 0.5 & 0.1
\\\\ 0.1 & 0.5 \\\\ \end{array} \right) .

The within-person components start from their stationary distribution:
their covariance matrix at the first occasion is the one they keep at
every later occasion, computed with
[`SSMCovEta()`](https://jeksterslab.github.io/simStateSpace/reference/SSMCovEta.md)
from the autoregressive and cross-lagged effects and the process noise
covariance matrix,

\left( \begin{array}{cc} \sigma\_{33} & \sigma\_{34} \\\\ \sigma\_{43} &
\sigma\_{44} \\\\ \end{array} \right) = \left( \begin{array}{cc} 0.73 &
0.222 \\\\ 0.222 & 0.625 \\\\ \end{array} \right) .

### R Function Arguments

The simulation functions take covariance matrices as lower triangular
Cholesky factors (the arguments ending in `_l`). Because the traits have
no process noise and there is no measurement error, `psi` and `theta`
have rows and columns of zeros, and their Cholesky factors are built
block by block.

\
`n`\
`#> [1] 2000`\
`time`\
`#> [1] 5`\
`mu0`\
`#> [1] 3 2 0 0`\
`sigma0`\
`#>      [,1] [,2]      [,3]      [,4]`\
`#> [1,]  1.0  0.5 0.0000000 0.0000000`\
`#> [2,]  0.5  1.0 0.0000000 0.0000000`\
`#> [3,]  0.0  0.0 0.7297462 0.2216425`\
`#> [4,]  0.0  0.0 0.2216425 0.6250344`\
`sigma0_l`` ``# sigma0_l <- t(chol(sigma0))`\
`#>      [,1]      [,2]      [,3]      [,4]`\
`#> [1,]  1.0 0.0000000 0.0000000 0.0000000`\
`#> [2,]  0.5 0.8660254 0.0000000 0.0000000`\
`#> [3,]  0.0 0.0000000 0.8542518 0.0000000`\
`#> [4,]  0.0 0.0000000 0.2594580 0.7468038`\
`alpha`\
`#> [1] 0 0 0 0`\
`beta`\
`#>      [,1] [,2] [,3] [,4]`\
`#> [1,]    1    0  0.0 0.00`\
`#> [2,]    0    1  0.0 0.00`\
`#> [3,]    0    0  0.5 0.15`\
`#> [4,]    0    0  0.1 0.40`\
`psi`\
`#>      [,1] [,2] [,3] [,4]`\
`#> [1,]    0    0  0.0  0.0`\
`#> [2,]    0    0  0.0  0.0`\
`#> [3,]    0    0  0.5  0.1`\
`#> [4,]    0    0  0.1  0.5`\
`psi_l`\
`#>      [,1] [,2]      [,3]      [,4]`\
`#> [1,]    0    0 0.0000000 0.0000000`\
`#> [2,]    0    0 0.0000000 0.0000000`\
`#> [3,]    0    0 0.7071068 0.0000000`\
`#> [4,]    0    0 0.1414214 0.6928203`\
`nu`\
`#> [1] 0 0`\
`lambda`\
`#>      [,1] [,2] [,3] [,4]`\
`#> [1,]    1    0    1    0`\
`#> [2,]    0    1    0    1`\
`theta`\
`#>      [,1] [,2]`\
`#> [1,]    0    0`\
`#> [2,]    0    0`\
`theta_l`\
`#>      [,1] [,2]`\
`#> [1,]    0    0`\
`#> [2,]    0    0`

### Visualizing the Dynamics Without Process Noise (n = 5 with Different Initial Condition)

Without process noise, each individual’s deviations shrink toward zero,
so each trajectory settles at the individual’s trait.

![](fig-vignettes-ri-clpm-no-error-ri-clpm-1.png)![](fig-vignettes-ri-clpm-no-error-ri-clpm-2.png)

### Using the `SimSSMFixed` Function from the `simStateSpace` Package to Simulate Data

Now we add the process noise and simulate the full data set.
[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) returns
the data in long format, one row per individual and time point, with the
columns `id`, `time`, `y1`, and `y2`.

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
`#>   id time       y1         y2`\
`#> 1  1    0 4.785347  3.5092972`\
`#> 2  1    1 4.758437  3.4784088`\
`#> 3  1    2 4.250888  3.0461680`\
`#> 4  1    3 4.140226  3.8609873`\
`#> 5  1    4 3.736337  4.0710355`\
`#> 6  2    0 3.817745 -0.2774656`\
[`summary`](https://rdrr.io/r/base/summary.html)`(``data``)`\
`#>        id              time         y1               y2        `\
`#>  Min.   :   1.0   Min.   :0   Min.   :-2.619   Min.   :-2.146  `\
`#>  1st Qu.: 500.8   1st Qu.:1   1st Qu.: 2.077   1st Qu.: 1.112  `\
`#>  Median :1000.5   Median :2   Median : 2.978   Median : 1.968  `\
`#>  Mean   :1000.5   Mean   :2   Mean   : 2.983   Mean   : 1.988  `\
`#>  3rd Qu.:1500.2   3rd Qu.:3   3rd Qu.: 3.902   3rd Qu.: 2.837  `\
`#>  Max.   :2000.0   Max.   :4   Max.   : 8.071   Max.   : 6.948`\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``sim``)`

![](fig-vignettes-ri-clpm-error-ri-clpm-1.png)![](fig-vignettes-ri-clpm-error-ri-clpm-2.png)

### The Same Matrices from `RICLPM2SSM()`

[`RICLPM2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/RICLPM2SSM.md)
builds the state space matrices above from the parameters of the model:
the means and covariance matrix of the traits and the parameters of the
within-person dynamics. It returns the arguments of
[`SimSSMFixed()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMFixed.md),
the names of the states, and which states carry the lagged effects
(`dynamic`).

\
`ssm`` ``<-`` `[`RICLPM2SSM`](https://jeksterslab.github.io/simStateSpace/reference/RICLPM2SSM.md)`(`\
`  mu ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``3``, ``2``)``,`\
`  sigma_trait_l ``=`` `[`t`](https://rdrr.io/r/base/t.html)`(`[`chol`](https://rdrr.io/r/base/chol.html)`(`[`matrix`](https://rdrr.io/r/base/matrix.html)`(``data ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``1.0``, ``0.5``, ``0.5``, ``1.0``)``, nrow ``=`` ``2``)``)``)``,`\
`  beta ``=`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(``data ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0.50``, ``0.10``, ``0.15``, ``0.40``)``, nrow ``=`` ``2``)``,`\
`  psi_l ``=`` `[`t`](https://rdrr.io/r/base/t.html)`(`[`chol`](https://rdrr.io/r/base/chol.html)`(`[`matrix`](https://rdrr.io/r/base/matrix.html)`(``data ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0.5``, ``0.1``, ``0.1``, ``0.5``)``, nrow ``=`` ``2``)``)``)`\
`)`\
`ssm`\
`#> `\
`#> State space form of the model: riclpm `\
`#> `\
`#> States: trait_1, trait_2, within_1, within_2 `\
`#> Dynamic states: within_1, within_2 `\
`#> `\
`#> mu0`\
`#>  trait_1  trait_2 within_1 within_2 `\
`#>        3        2        0        0 `\
`#> `\
`#> sigma0_l`\
`#>          trait_1 trait_2 within_1 within_2`\
`#> trait_1      1.0   0.000   0.0000   0.0000`\
`#> trait_2      0.5   0.866   0.0000   0.0000`\
`#> within_1     0.0   0.000   0.8543   0.0000`\
`#> within_2     0.0   0.000   0.2595   0.7468`\
`#> `\
`#> alpha`\
`#>  trait_1  trait_2 within_1 within_2 `\
`#>        0        0        0        0 `\
`#> `\
`#> beta`\
`#>          trait_1 trait_2 within_1 within_2`\
`#> trait_1        1       0      0.0     0.00`\
`#> trait_2        0       1      0.0     0.00`\
`#> within_1       0       0      0.5     0.15`\
`#> within_2       0       0      0.1     0.40`\
`#> `\
`#> psi_l`\
`#>          trait_1 trait_2 within_1 within_2`\
`#> trait_1        0       0   0.0000   0.0000`\
`#> trait_2        0       0   0.0000   0.0000`\
`#> within_1       0       0   0.7071   0.0000`\
`#> within_2       0       0   0.1414   0.6928`\
`#> `\
`#> nu`\
`#> y_1 y_2 `\
`#>   0   0 `\
`#> `\
`#> lambda`\
`#>     trait_1 trait_2 within_1 within_2`\
`#> y_1       1       0        1        0`\
`#> y_2       0       1        0        1`\
`#> `\
`#> theta_l`\
`#>     y_1 y_2`\
`#> y_1   0   0`\
`#> y_2   0   0`\
[`all.equal`](https://rdrr.io/r/base/all.equal.html)`(`\
`  target ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(``mu0``, ``sigma0_l``, ``alpha``, ``beta``, ``psi_l``, ``nu``, ``lambda``, ``theta_l``)``,`\
`  current ``=`` `[`unclass`](https://rdrr.io/r/base/class.html)`(``ssm``)``[`\
`    `[`c`](https://rdrr.io/r/base/c.html)`(``"mu0"``, ``"sigma0_l"``, ``"alpha"``, ``"beta"``, ``"psi_l"``, ``"nu"``, ``"lambda"``, ``"theta_l"``)`\
`  ``]``,`\
`  check.attributes ``=`` ``FALSE`\
`)`\
`#> [1] TRUE`

[`SimSSMRICLPM()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMRICLPM.md)
simulates from these parameters directly, with the same arguments plus
`n` and `time`.

## Model Fitting

The same simulated data are fitted as a state space model with `dynr`
and `OpenMx` and as a structural equation model (SEM) with `lavaan` and
`OpenMx`. All of them estimate the parameters by maximum likelihood. The
section Population Values and Estimates compares their estimates with
the population values.

### dynr

We fit the model with `dynr`, which estimates state space models by
maximum likelihood using the Kalman filter.

A `dynr` model is built from pieces that match the equations above: the
data, the initial condition, the measurement model, the dynamic model,
and the noise. Each parameter gets a name (for example, `beta_3_4` for
\beta\_{34}), and the same name used in two places means one shared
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
`  observed ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"y1"``, ``"y2"``)`\
`)`

#### Prepare Initial Condition

The means of the traits are estimated; the means of the within-person
components are fixed at zero. The covariance matrix has two free blocks,
the traits and the within-person components at the first occasion; the
covariances between the blocks are fixed at zero.

\
`dynr_initial`` ``<-`` ``dynr``::`[`prep.initial`](https://rdrr.io/pkg/dynr/man/prep.initial.html)`(`\
`  values.inistate ``=`` ``mu0``,`\
`  params.inistate ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"mu0_1_1"``, ``"mu0_2_1"``, ``"fixed"``, ``"fixed"``)``,`\
`  values.inicov ``=`` ``sigma0``,`\
`  params.inicov ``=`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(`\
`    data ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(`\
`      ``"sigma0_1_1"``, ``"sigma0_2_1"``, ``"fixed"``, ``"fixed"``,`\
`      ``"sigma0_2_1"``, ``"sigma0_2_2"``, ``"fixed"``, ``"fixed"``,`\
`      ``"fixed"``, ``"fixed"``, ``"sigma0_3_3"``, ``"sigma0_4_3"``,`\
`      ``"fixed"``, ``"fixed"``, ``"sigma0_4_3"``, ``"sigma0_4_4"`\
`    ``)``,`\
`    nrow ``=`` ``4`\
`  ``)`\
`)`

#### Prepare Measurement Model

The loadings are fixed: each observed variable is its trait plus its
within-person component.

\
`dynr_measurement`` ``<-`` ``dynr``::`[`prep.measurement`](https://rdrr.io/pkg/dynr/man/prep.measurement.html)`(`\
`  values.load ``=`` ``lambda``,`\
`  params.load ``=`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(``data ``=`` ``"fixed"``, nrow ``=`` ``2``, ncol ``=`` ``4``)``,`\
`  state.names ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"eta_1"``, ``"eta_2"``, ``"eta_3"``, ``"eta_4"``)``,`\
`  obs.names ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"y1"``, ``"y2"``)`\
`)`

#### Prepare Dynamic Process

Each formula is one row of the dynamic equation. The traits carry over
unchanged; the within-person components have the autoregressive and
cross-lagged effects.

\
`dynr_dynamics`` ``<-`` ``dynr``::`[`prep.formulaDynamics`](https://rdrr.io/pkg/dynr/man/prep.formulaDynamics.html)`(`\
`  formula ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(`\
`    ``eta_1`` ``~`` ``eta_1``,`\
`    ``eta_2`` ``~`` ``eta_2``,`\
`    ``eta_3`` ``~`` ``beta_3_3`` ``*`` ``eta_3`` ``+`` ``beta_3_4`` ``*`` ``eta_4``,`\
`    ``eta_4`` ``~`` ``beta_4_3`` ``*`` ``eta_3`` ``+`` ``beta_4_4`` ``*`` ``eta_4`\
`  ``)``,`\
`  startval ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(`\
`    beta_3_3 ``=`` ``beta``[``3``, ``3``]``, beta_3_4 ``=`` ``beta``[``3``, ``4``]``,`\
`    beta_4_3 ``=`` ``beta``[``4``, ``3``]``, beta_4_4 ``=`` ``beta``[``4``, ``4``]`\
`  ``)``,`\
`  isContinuousTime ``=`` ``FALSE`\
`)`

#### Prepare Process Noise

Only the within-person components have process noise. The measurement
error is fixed at zero.

\
`dynr_noise`` ``<-`` ``dynr``::`[`prep.noise`](https://rdrr.io/pkg/dynr/man/prep.noise.html)`(`\
`  values.latent ``=`` ``psi``,`\
`  params.latent ``=`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(`\
`    data ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(`\
`      ``"fixed"``, ``"fixed"``, ``"fixed"``, ``"fixed"``,`\
`      ``"fixed"``, ``"fixed"``, ``"fixed"``, ``"fixed"``,`\
`      ``"fixed"``, ``"fixed"``, ``"psi_3_3"``, ``"psi_4_3"``,`\
`      ``"fixed"``, ``"fixed"``, ``"psi_4_3"``, ``"psi_4_4"`\
`    ``)``,`\
`    nrow ``=`` ``4`\
`  ``)``,`\
`  values.observed ``=`` ``theta``,`\
`  params.observed ``=`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(``data ``=`` ``"fixed"``, nrow ``=`` ``2``, ncol ``=`` ``2``)`\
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
`  outfile ``=`` ``"ri-clpm.c"`\
`)`

The plot below shows the model equations with the parameter names.

![](fig-vignettes-ri-clpm-model-ri-clpm-1.png)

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
`#> Original fitted parameters:  0.4687625 0.1400854 0.06179288 0.3956198 `\
`#> -0.6977308 0.1725888 -0.7642126 2.987923 1.991662 0.07834838 0.4952377 `\
`#> -0.2896519 -0.3914968 0.319038 -0.5485416 `\
`#> `\
`#> Transformed fitted parameters:  0.4687625 0.1400854 0.06179288 0.3956198 `\
`#> 0.4977134 0.08589975 0.4805258 2.987923 1.991662 1.081499 0.5355993 1.013773 `\
`#> 0.6760442 0.2156838 0.6466032 `\
`#> `\
`#> Doing end processing`\
`#> Successful trial`\
`#> Total Time: 30.77492 `\
`#> Backend Time: 30.38489`

#### Summary

The summary lists each estimate with its standard error, t value,
confidence interval, and p value.

\
[`summary`](https://rdrr.io/r/base/summary.html)`(``results``)`\
`#> Coefficients:`\
`#>            Estimate Std. Error t value ci.lower ci.upper             Pr(>|t|)`\
`#> beta_3_3    0.46876    0.02037  23.011  0.42884  0.50869 < 0.0000000000000002`\
`#> beta_3_4    0.14008    0.01645   8.516  0.10785  0.17232 < 0.0000000000000002`\
`#> beta_4_3    0.06179    0.01631   3.788  0.02982  0.09377            0.0000765`\
`#> beta_4_4    0.39562    0.01952  20.264  0.35736  0.43388 < 0.0000000000000002`\
`#> psi_3_3     0.49771    0.01073  46.400  0.47669  0.51874 < 0.0000000000000002`\
`#> psi_4_3     0.08590    0.00767  11.199  0.07087  0.10093 < 0.0000000000000002`\
`#> psi_4_4     0.48053    0.01037  46.344  0.46020  0.50085 < 0.0000000000000002`\
`#> mu0_1_1     2.98792    0.02625 113.832  2.93648  3.03937 < 0.0000000000000002`\
`#> mu0_2_1     1.99166    0.02496  79.801  1.94274  2.04058 < 0.0000000000000002`\
`#> sigma0_1_1  1.08150    0.04762  22.712  0.98817  1.17483 < 0.0000000000000002`\
`#> sigma0_2_1  0.53560    0.03526  15.188  0.46648  0.60472 < 0.0000000000000002`\
`#> sigma0_2_2  1.01377    0.04185  24.225  0.93175  1.09579 < 0.0000000000000002`\
`#> sigma0_3_3  0.67604    0.03363  20.100  0.61012  0.74197 < 0.0000000000000002`\
`#> sigma0_4_3  0.21568    0.02392   9.016  0.16880  0.26257 < 0.0000000000000002`\
`#> sigma0_4_4  0.64660    0.02967  21.797  0.58846  0.70474 < 0.0000000000000002`\
`#>               `\
`#> beta_3_3   ***`\
`#> beta_3_4   ***`\
`#> beta_4_3   ***`\
`#> beta_4_4   ***`\
`#> psi_3_3    ***`\
`#> psi_4_3    ***`\
`#> psi_4_4    ***`\
`#> mu0_1_1    ***`\
`#> mu0_2_1    ***`\
`#> sigma0_1_1 ***`\
`#> sigma0_2_1 ***`\
`#> sigma0_2_2 ***`\
`#> sigma0_3_3 ***`\
`#> sigma0_4_3 ***`\
`#> sigma0_4_4 ***`\
`#> ---`\
`#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1`\
`#> `\
`#> -2 log-likelihood value at convergence = 49468.42`\
`#> AIC = 49498.42`\
`#> BIC = 49606.57`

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

The matrices of the model, with the dynr labels. There is no measurement
error (`R` is zero).

\
`observed`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"y1"``, ``"y2"``)`\
`states`` ``<-`` `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"eta_"``, ``1``:``4``)`\
`labels_beta`` ``<-`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(``data ``=`` ``NA_character_``, nrow ``=`` ``4``, ncol ``=`` ``4``)`\
`labels_beta``[``3``:``4``, ``3``:``4``]`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"beta_3_3"``, ``"beta_4_3"``, ``"beta_3_4"``, ``"beta_4_4"``)`\
`labels_psi`` ``<-`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(``data ``=`` ``NA_character_``, nrow ``=`` ``4``, ncol ``=`` ``4``)`\
`labels_psi``[``3``:``4``, ``3``:``4``]`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"psi_3_3"``, ``"psi_4_3"``, ``"psi_4_3"``, ``"psi_4_4"``)`\
`labels_sigma0`` ``<-`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(``data ``=`` ``NA_character_``, nrow ``=`` ``4``, ncol ``=`` ``4``)`\
`labels_sigma0``[``1``:``2``, ``1``:``2``]`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(`\
`  ``"sigma0_1_1"``, ``"sigma0_2_1"``, ``"sigma0_2_1"``, ``"sigma0_2_2"`\
`)`\
`labels_sigma0``[``3``:``4``, ``3``:``4``]`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(`\
`  ``"sigma0_3_3"``, ``"sigma0_4_3"``, ``"sigma0_4_3"``, ``"sigma0_4_4"`\
`)`\
`mx_a`` ``<-`` ``OpenMx``::`[`mxMatrix`](https://rdrr.io/pkg/OpenMx/man/mxMatrix.html)`(`\
`  type ``=`` ``"Full"``,`\
`  nrow ``=`` ``4``,`\
`  ncol ``=`` ``4``,`\
`  free ``=`` ``!`[`is.na`](https://rdrr.io/r/base/NA.html)`(``labels_beta``)``,`\
`  values ``=`` ``beta``,`\
`  labels ``=`` ``labels_beta``,`\
`  name ``=`` ``"A"`\
`)`\
`mx_b`` ``<-`` ``OpenMx``::`[`mxMatrix`](https://rdrr.io/pkg/OpenMx/man/mxMatrix.html)`(`\
`  type ``=`` ``"Full"``,`\
`  nrow ``=`` ``4``,`\
`  ncol ``=`` ``1``,`\
`  free ``=`` ``FALSE``,`\
`  values ``=`` ``alpha``,`\
`  name ``=`` ``"B"`\
`)`\
`mx_c`` ``<-`` ``OpenMx``::`[`mxMatrix`](https://rdrr.io/pkg/OpenMx/man/mxMatrix.html)`(`\
`  type ``=`` ``"Full"``,`\
`  nrow ``=`` ``2``,`\
`  ncol ``=`` ``4``,`\
`  free ``=`` ``FALSE``,`\
`  values ``=`` ``lambda``,`\
`  dimnames ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(``observed``, ``states``)``,`\
`  name ``=`` ``"C"`\
`)`\
`mx_d`` ``<-`` ``OpenMx``::`[`mxMatrix`](https://rdrr.io/pkg/OpenMx/man/mxMatrix.html)`(`\
`  type ``=`` ``"Full"``,`\
`  nrow ``=`` ``2``,`\
`  ncol ``=`` ``1``,`\
`  free ``=`` ``FALSE``,`\
`  values ``=`` ``nu``,`\
`  name ``=`` ``"D"`\
`)`\
`mx_q`` ``<-`` ``OpenMx``::`[`mxMatrix`](https://rdrr.io/pkg/OpenMx/man/mxMatrix.html)`(`\
`  type ``=`` ``"Full"``,`\
`  nrow ``=`` ``4``,`\
`  ncol ``=`` ``4``,`\
`  free ``=`` ``!`[`is.na`](https://rdrr.io/r/base/NA.html)`(``labels_psi``)``,`\
`  values ``=`` ``psi``,`\
`  labels ``=`` ``labels_psi``,`\
`  name ``=`` ``"Q"`\
`)`\
`mx_r`` ``<-`` ``OpenMx``::`[`mxMatrix`](https://rdrr.io/pkg/OpenMx/man/mxMatrix.html)`(`\
`  type ``=`` ``"Full"``,`\
`  nrow ``=`` ``2``,`\
`  ncol ``=`` ``2``,`\
`  free ``=`` ``FALSE``,`\
`  values ``=`` ``theta``,`\
`  name ``=`` ``"R"`\
`)`\
`mx_mu0`` ``<-`` ``OpenMx``::`[`mxMatrix`](https://rdrr.io/pkg/OpenMx/man/mxMatrix.html)`(`\
`  type ``=`` ``"Full"``,`\
`  nrow ``=`` ``4``,`\
`  ncol ``=`` ``1``,`\
`  free ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``TRUE``, ``TRUE``, ``FALSE``, ``FALSE``)``,`\
`  values ``=`` ``mu0``,`\
`  labels ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"mu0_1_1"``, ``"mu0_2_1"``, ``NA``, ``NA``)``,`\
`  name ``=`` ``"mu0"`\
`)`\
`mx_sigma0`` ``<-`` ``OpenMx``::`[`mxMatrix`](https://rdrr.io/pkg/OpenMx/man/mxMatrix.html)`(`\
`  type ``=`` ``"Full"``,`\
`  nrow ``=`` ``4``,`\
`  ncol ``=`` ``4``,`\
`  free ``=`` ``!`[`is.na`](https://rdrr.io/r/base/NA.html)`(``labels_sigma0``)``,`\
`  values ``=`` ``sigma0``,`\
`  labels ``=`` ``labels_sigma0``,`\
`  name ``=`` ``"sigma0"`\
`)`

Each individual gets a group. Every group has the same expectation,
whose matrices are those of the parent model (`ri_clpm.A`, and so on),
and its own data and fit function. The parent model holds the matrices,
the constant input `u`, the algebras for \boldsymbol{x}\_{0} and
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
  A = "ri_clpm.A",
  B = "ri_clpm.B",
  C = "ri_clpm.C",
  D = "ri_clpm.D",
  Q = "ri_clpm.Q",
  R = "ri_clpm.R",
  x0 = "ri_clpm.x0",
  P0 = "ri_clpm.P0",
  u = "ri_clpm.u"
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
  name = "ri_clpm",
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
Fit attempt 0, fit=49468.4158093284, new current best! (was 49482.6738513984)
                                                                             
#> 
#>  Solution found!  Final fit=49468.416 (started at 49482.674)  (1 attempt(s): 1 valid, 0 errors)
summary(fit_mx_ssm)
#> Summary of ri_clpm 
#>  
#> free parameters:
#>          name matrix row col   Estimate   Std.Error A
#> 1    beta_3_3      A   3   3 0.46892006 0.020357448  
#> 2    beta_4_3      A   4   3 0.06198303 0.016311107  
#> 3    beta_3_4      A   3   4 0.14026396 0.016444425  
#> 4    beta_4_4      A   4   4 0.39576267 0.019516497  
#> 5     psi_3_3      Q   3   3 0.49779783 0.010719872  
#> 6     psi_4_3      Q   4   3 0.08599355 0.007670283  
#> 7     psi_4_4      Q   4   4 0.48061624 0.010365543  
#> 8     mu0_1_1    mu0   1   1 2.98803211 0.026248286  
#> 9     mu0_2_1    mu0   2   1 1.99176556 0.024955455  
#> 10 sigma0_1_1 sigma0   1   1 1.08131251 0.047438453  
#> 11 sigma0_2_1 sigma0   2   1 0.53546476 0.035205367  
#> 12 sigma0_2_2 sigma0   2   2 1.01370688 0.041796624  
#> 13 sigma0_3_3 sigma0   3   3 0.67612300 0.033517879  
#> 14 sigma0_4_3 sigma0   4   3 0.21577639 0.023931520  
#> 15 sigma0_4_4 sigma0   4   4 0.64670635 0.029662419  
#> 
#> Model Statistics: 
#>                |  Parameters  |  Degrees of Freedom  |  Fit (-2lnL units)
#>        Model:             15                  19985              49468.42
#>    Saturated:             NA                     NA                    NA
#> Independence:             NA                     NA                    NA
#> Number of observations/statistics: 10000/20000
#> 
#> Information Criteria: 
#>       |  df Penalty  |  Parameters Penalty  |  Sample-Size Adjusted
#> AIC:       9498.416               49498.42                 49498.46
#> BIC:    -134600.237               49606.57                 49558.90
#> To get additional fit indices, see help(mxRefModels)
#> timestamp: 2026-12-16 23:14:33 
#> Wall clock time: 29.91233 secs 
#> optimizer:  SLSQP 
#> OpenMx version number: 2.23.3 
#> Need help?  See help(mxSummary)
```

### lavaan: Structural Equation Model

The same model in SEM form, fitted with `lavaan`, should give nearly the
same estimates. In SEM, each variable at each occasion is a separate
observed variable in one row per individual (wide format). Each trait is
a factor with loadings of 1 on all occasions of its variable, and each
within-person component is a factor with a loading of 1 on one observed
variable.

#### Wide Data Set

[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) with
`long = FALSE` returns the data in wide format, with the columns `y1_0`,
`y2_0`, `y1_1`, and so on, for the variable and the occasion.

\
`data_wide`` ``<-`` `[`as.data.frame`](https://rdrr.io/r/base/as.data.frame.html)`(``sim``, long ``=`` ``FALSE``)`\
[`head`](https://rdrr.io/r/utils/head.html)`(``data_wide``)`\
`#>   id     y1_0       y2_0     y1_1       y2_1     y1_2      y2_2     y1_3`\
`#> 1  1 4.785347  3.5092972 4.758437  3.4784088 4.250888 3.0461680 4.140226`\
`#> 2  2 3.817745 -0.2774656 2.862270  0.3853853 1.406240 0.6507028 2.209588`\
`#> 3  3 3.522707  0.9306157 3.149694  0.5750247 2.908617 0.7347837 2.661809`\
`#> 4  4 1.903810 -0.2370393 1.303083 -0.2325082 2.098658 0.8861675 2.326190`\
`#> 5  5 2.870433  3.2662374 2.739691  4.6945798 1.780855 2.6131866 1.442110`\
`#> 6  6 5.227972  1.7285270 5.823289  1.1025812 4.059610 1.8672333 3.877255`\
`#>         y2_3     y1_4       y2_4`\
`#> 1  3.8609873 3.736337  4.0710355`\
`#> 2  0.2949086 2.555893  0.4813110`\
`#> 3  0.4009566 2.359547  0.5418111`\
`#> 4 -0.6644187 2.777429 -0.1732977`\
`#> 5  2.6954513 1.660217  3.7470628`\
`#> 6  1.0967300 3.442963 -0.2470748`

#### Model

The model has the same structure for every occasion, so we write it with
[`paste0()`](https://rdrr.io/r/base/paste.html). The parameter labels
match the dynr names. Giving the lagged effects and the residual
variances the same label on every occasion constrains them to be equal
over time, as in the state space model.

\
`waves`` ``<-`` ``0``:``(``time`` ``-`` ``1``)`\
`now`` ``<-`` ``waves``[``-``1``]`\
`before`` ``<-`` ``waves``[``-``time``]`\
`model`` ``<-`` `[`paste`](https://rdrr.io/r/base/paste.html)`(`\
`  `[`c`](https://rdrr.io/r/base/c.html)`(`\
`    ``"# traits: loadings fixed at 1"``,`\
`    `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"eta_1 =~ "``, `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"1 * y1_"``, ``waves``, collapse ``=`` ``" + "``)``)``,`\
`    `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"eta_2 =~ "``, `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"1 * y2_"``, ``waves``, collapse ``=`` ``" + "``)``)``,`\
`    ``"# within-person components"``,`\
`    `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"w1_"``, ``waves``, ``" =~ 1 * y1_"``, ``waves``)``,`\
`    `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"w2_"``, ``waves``, ``" =~ 1 * y2_"``, ``waves``)``,`\
`    ``"# autoregressive and cross-lagged effects"``,`\
`    `[`paste0`](https://rdrr.io/r/base/paste.html)`(`\
`      ``"w1_"``, ``now``, ``" ~ beta_3_3 * w1_"``, ``before``, ``" + beta_3_4 * w2_"``, ``before`\
`    ``)``,`\
`    `[`paste0`](https://rdrr.io/r/base/paste.html)`(`\
`      ``"w2_"``, ``now``, ``" ~ beta_4_3 * w1_"``, ``before``, ``" + beta_4_4 * w2_"``, ``before`\
`    ``)``,`\
`    ``"# within-person components at the first occasion"``,`\
`    ``"w1_0 ~~ sigma0_3_3 * w1_0"``,`\
`    ``"w2_0 ~~ sigma0_4_4 * w2_0"``,`\
`    ``"w1_0 ~~ sigma0_4_3 * w2_0"``,`\
`    ``"# process noise at later occasions"``,`\
`    `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"w1_"``, ``now``, ``" ~~ psi_3_3 * w1_"``, ``now``)``,`\
`    `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"w2_"``, ``now``, ``" ~~ psi_4_4 * w2_"``, ``now``)``,`\
`    `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"w1_"``, ``now``, ``" ~~ psi_4_3 * w2_"``, ``now``)``,`\
`    ``"# traits: means, variances, and covariance"``,`\
`    ``"eta_1 ~ mu0_1_1 * 1"``,`\
`    ``"eta_2 ~ mu0_2_1 * 1"``,`\
`    ``"eta_1 ~~ sigma0_1_1 * eta_1"``,`\
`    ``"eta_2 ~~ sigma0_2_2 * eta_2"``,`\
`    ``"eta_1 ~~ sigma0_2_1 * eta_2"``,`\
`    ``"# traits are uncorrelated with the first within-person components"``,`\
`    ``"eta_1 ~~ 0 * w1_0 + 0 * w2_0"``,`\
`    ``"eta_2 ~~ 0 * w1_0 + 0 * w2_0"``,`\
`    ``"# no measurement error and no observed intercepts"``,`\
`    `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"y1_"``, ``waves``, ``" ~~ 0 * y1_"``, ``waves``)``,`\
`    `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"y2_"``, ``waves``, ``" ~~ 0 * y2_"``, ``waves``)``,`\
`    `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"y1_"``, ``waves``, ``" ~ 0 * 1"``)``,`\
`    `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"y2_"``, ``waves``, ``" ~ 0 * 1"``)`\
`  ``)``,`\
`  collapse ``=`` ``"\n"`\
`)`\
[`cat`](https://rdrr.io/r/base/cat.html)`(``model``)`\
`#> # traits: loadings fixed at 1`\
`#> eta_1 =~ 1 * y1_0 + 1 * y1_1 + 1 * y1_2 + 1 * y1_3 + 1 * y1_4`\
`#> eta_2 =~ 1 * y2_0 + 1 * y2_1 + 1 * y2_2 + 1 * y2_3 + 1 * y2_4`\
`#> # within-person components`\
`#> w1_0 =~ 1 * y1_0`\
`#> w1_1 =~ 1 * y1_1`\
`#> w1_2 =~ 1 * y1_2`\
`#> w1_3 =~ 1 * y1_3`\
`#> w1_4 =~ 1 * y1_4`\
`#> w2_0 =~ 1 * y2_0`\
`#> w2_1 =~ 1 * y2_1`\
`#> w2_2 =~ 1 * y2_2`\
`#> w2_3 =~ 1 * y2_3`\
`#> w2_4 =~ 1 * y2_4`\
`#> # autoregressive and cross-lagged effects`\
`#> w1_1 ~ beta_3_3 * w1_0 + beta_3_4 * w2_0`\
`#> w1_2 ~ beta_3_3 * w1_1 + beta_3_4 * w2_1`\
`#> w1_3 ~ beta_3_3 * w1_2 + beta_3_4 * w2_2`\
`#> w1_4 ~ beta_3_3 * w1_3 + beta_3_4 * w2_3`\
`#> w2_1 ~ beta_4_3 * w1_0 + beta_4_4 * w2_0`\
`#> w2_2 ~ beta_4_3 * w1_1 + beta_4_4 * w2_1`\
`#> w2_3 ~ beta_4_3 * w1_2 + beta_4_4 * w2_2`\
`#> w2_4 ~ beta_4_3 * w1_3 + beta_4_4 * w2_3`\
`#> # within-person components at the first occasion`\
`#> w1_0 ~~ sigma0_3_3 * w1_0`\
`#> w2_0 ~~ sigma0_4_4 * w2_0`\
`#> w1_0 ~~ sigma0_4_3 * w2_0`\
`#> # process noise at later occasions`\
`#> w1_1 ~~ psi_3_3 * w1_1`\
`#> w1_2 ~~ psi_3_3 * w1_2`\
`#> w1_3 ~~ psi_3_3 * w1_3`\
`#> w1_4 ~~ psi_3_3 * w1_4`\
`#> w2_1 ~~ psi_4_4 * w2_1`\
`#> w2_2 ~~ psi_4_4 * w2_2`\
`#> w2_3 ~~ psi_4_4 * w2_3`\
`#> w2_4 ~~ psi_4_4 * w2_4`\
`#> w1_1 ~~ psi_4_3 * w2_1`\
`#> w1_2 ~~ psi_4_3 * w2_2`\
`#> w1_3 ~~ psi_4_3 * w2_3`\
`#> w1_4 ~~ psi_4_3 * w2_4`\
`#> # traits: means, variances, and covariance`\
`#> eta_1 ~ mu0_1_1 * 1`\
`#> eta_2 ~ mu0_2_1 * 1`\
`#> eta_1 ~~ sigma0_1_1 * eta_1`\
`#> eta_2 ~~ sigma0_2_2 * eta_2`\
`#> eta_1 ~~ sigma0_2_1 * eta_2`\
`#> # traits are uncorrelated with the first within-person components`\
`#> eta_1 ~~ 0 * w1_0 + 0 * w2_0`\
`#> eta_2 ~~ 0 * w1_0 + 0 * w2_0`\
`#> # no measurement error and no observed intercepts`\
`#> y1_0 ~~ 0 * y1_0`\
`#> y1_1 ~~ 0 * y1_1`\
`#> y1_2 ~~ 0 * y1_2`\
`#> y1_3 ~~ 0 * y1_3`\
`#> y1_4 ~~ 0 * y1_4`\
`#> y2_0 ~~ 0 * y2_0`\
`#> y2_1 ~~ 0 * y2_1`\
`#> y2_2 ~~ 0 * y2_2`\
`#> y2_3 ~~ 0 * y2_3`\
`#> y2_4 ~~ 0 * y2_4`\
`#> y1_0 ~ 0 * 1`\
`#> y1_1 ~ 0 * 1`\
`#> y1_2 ~ 0 * 1`\
`#> y1_3 ~ 0 * 1`\
`#> y1_4 ~ 0 * 1`\
`#> y2_0 ~ 0 * 1`\
`#> y2_1 ~ 0 * 1`\
`#> y2_2 ~ 0 * 1`\
`#> y2_3 ~ 0 * 1`\
`#> y2_4 ~ 0 * 1`

[`lavaan::lavaan()`](https://rdrr.io/pkg/lavaan/man/lavaan.html) adds
nothing to the model by itself, so every parameter above is exactly the
one written.

\
`fit_lavaan`` ``<-`` ``lavaan``::`[`lavaan`](https://rdrr.io/pkg/lavaan/man/lavaan.html)`(`\
`  model ``=`` ``model``,`\
`  data ``=`` ``data_wide`\
`)`\
`lavaan``::``summary``(``fit_lavaan``)`\
`#> lavaan 0.7-4 ended normally after 60 iterations`\
`#> `\
`#>   Estimator                                         ML`\
`#>   Optimization method                           NLMINB`\
`#>   Number of model parameters                        36`\
`#>   Number of equality constraints                    21`\
`#> `\
`#>   Number of observations                          2000`\
`#> `\
`#> Model Test User Model:`\
`#>                                                       `\
`#>   Test statistic                                67.942`\
`#>   Degrees of freedom                                50`\
`#>   P-value (Chi-square)                           0.046`\
`#>                                                       `\
`#>   Browne's residual (NT model-based) test             `\
`#>   Test statistic                                67.650`\
`#>   Degrees of freedom                                50`\
`#>   P-value (Chi-square)                           0.049`\
`#> `\
`#> Parameter Estimates:`\
`#> `\
`#>   Standard errors                             Standard`\
`#>   Information                                 Expected`\
`#>   Information saturated (h1) model          Structured`\
`#> `\
`#> Latent Variables:`\
`#>                    Estimate  Std.Err  z-value  P(>|z|)`\
`#>   eta_1 =~                                            `\
`#>     y1_0              1.000                           `\
`#>     y1_1              1.000                           `\
`#>     y1_2              1.000                           `\
`#>     y1_3              1.000                           `\
`#>     y1_4              1.000                           `\
`#>   eta_2 =~                                            `\
`#>     y2_0              1.000                           `\
`#>     y2_1              1.000                           `\
`#>     y2_2              1.000                           `\
`#>     y2_3              1.000                           `\
`#>     y2_4              1.000                           `\
`#>   w1_0 =~                                             `\
`#>     y1_0              1.000                           `\
`#>   w1_1 =~                                             `\
`#>     y1_1              1.000                           `\
`#>   w1_2 =~                                             `\
`#>     y1_2              1.000                           `\
`#>   w1_3 =~                                             `\
`#>     y1_3              1.000                           `\
`#>   w1_4 =~                                             `\
`#>     y1_4              1.000                           `\
`#>   w2_0 =~                                             `\
`#>     y2_0              1.000                           `\
`#>   w2_1 =~                                             `\
`#>     y2_1              1.000                           `\
`#>   w2_2 =~                                             `\
`#>     y2_2              1.000                           `\
`#>   w2_3 =~                                             `\
`#>     y2_3              1.000                           `\
`#>   w2_4 =~                                             `\
`#>     y2_4              1.000                           `\
`#> `\
`#> Regressions:`\
`#>                    Estimate  Std.Err  z-value  P(>|z|)`\
`#>   w1_1 ~                                              `\
`#>     w1_0   (b_3_3)    0.469    0.020   23.716    0.000`\
`#>     w2_0   (b_3_4)    0.140    0.016    8.659    0.000`\
`#>   w1_2 ~                                              `\
`#>     w1_1   (b_3_3)    0.469    0.020   23.716    0.000`\
`#>     w2_1   (b_3_4)    0.140    0.016    8.659    0.000`\
`#>   w1_3 ~                                              `\
`#>     w1_2   (b_3_3)    0.469    0.020   23.716    0.000`\
`#>     w2_2   (b_3_4)    0.140    0.016    8.659    0.000`\
`#>   w1_4 ~                                              `\
`#>     w1_3   (b_3_3)    0.469    0.020   23.716    0.000`\
`#>     w2_3   (b_3_4)    0.140    0.016    8.659    0.000`\
`#>   w2_1 ~                                              `\
`#>     w1_0   (b_4_3)    0.062    0.016    3.876    0.000`\
`#>     w2_0   (b_4_4)    0.396    0.019   20.603    0.000`\
`#>   w2_2 ~                                              `\
`#>     w1_1   (b_4_3)    0.062    0.016    3.876    0.000`\
`#>     w2_1   (b_4_4)    0.396    0.019   20.603    0.000`\
`#>   w2_3 ~                                              `\
`#>     w1_2   (b_4_3)    0.062    0.016    3.876    0.000`\
`#>     w2_2   (b_4_4)    0.396    0.019   20.603    0.000`\
`#>   w2_4 ~                                              `\
`#>     w1_3   (b_4_3)    0.062    0.016    3.876    0.000`\
`#>     w2_3   (b_4_4)    0.396    0.019   20.603    0.000`\
`#> `\
`#> Covariances:`\
`#>                    Estimate  Std.Err  z-value  P(>|z|)`\
`#>   w1_0 ~~                                             `\
`#>     w2_0    (s0_4)    0.216    0.024    8.927    0.000`\
`#>  .w1_1 ~~                                             `\
`#>    .w2_1    (p_4_)    0.086    0.007   11.476    0.000`\
`#>  .w1_2 ~~                                             `\
`#>    .w2_2    (p_4_)    0.086    0.007   11.476    0.000`\
`#>  .w1_3 ~~                                             `\
`#>    .w2_3    (p_4_)    0.086    0.007   11.476    0.000`\
`#>  .w1_4 ~~                                             `\
`#>    .w2_4    (p_4_)    0.086    0.007   11.476    0.000`\
`#>   eta_1 ~~                                            `\
`#>     eta_2   (s0_2)    0.535    0.035   15.248    0.000`\
`#>     w1_0              0.000                           `\
`#>     w2_0              0.000                           `\
`#>   eta_2 ~~                                            `\
`#>     w1_0              0.000                           `\
`#>     w2_0              0.000                           `\
`#> `\
`#> Intercepts:`\
`#>                    Estimate  Std.Err  z-value  P(>|z|)`\
`#>     eta_1   (m0_1)    2.988    0.026  113.876    0.000`\
`#>     eta_2   (m0_2)    1.992    0.025   79.841    0.000`\
`#>    .y1_0              0.000                           `\
`#>    .y1_1              0.000                           `\
`#>    .y1_2              0.000                           `\
`#>    .y1_3              0.000                           `\
`#>    .y1_4              0.000                           `\
`#>    .y2_0              0.000                           `\
`#>    .y2_1              0.000                           `\
`#>    .y2_2              0.000                           `\
`#>    .y2_3              0.000                           `\
`#>    .y2_4              0.000                           `\
`#> `\
`#> Variances:`\
`#>                    Estimate  Std.Err  z-value  P(>|z|)`\
`#>     w1_0    (s0_3)    0.676    0.034   19.951    0.000`\
`#>     w2_0    (s0_4)    0.647    0.030   21.671    0.000`\
`#>    .w1_1    (p_3_)    0.498    0.010   47.630    0.000`\
`#>    .w1_2    (p_3_)    0.498    0.010   47.630    0.000`\
`#>    .w1_3    (p_3_)    0.498    0.010   47.630    0.000`\
`#>    .w1_4    (p_3_)    0.498    0.010   47.630    0.000`\
`#>    .w2_1    (p_4_)    0.481    0.010   47.160    0.000`\
`#>    .w2_2    (p_4_)    0.481    0.010   47.160    0.000`\
`#>    .w2_3    (p_4_)    0.481    0.010   47.160    0.000`\
`#>    .w2_4    (p_4_)    0.481    0.010   47.160    0.000`\
`#>     eta_1   (s0_1)    1.081    0.047   22.808    0.000`\
`#>     eta_2   (s0_2)    1.014    0.042   24.334    0.000`\
`#>    .y1_0              0.000                           `\
`#>    .y1_1              0.000                           `\
`#>    .y1_2              0.000                           `\
`#>    .y1_3              0.000                           `\
`#>    .y1_4              0.000                           `\
`#>    .y2_0              0.000                           `\
`#>    .y2_1              0.000                           `\
`#>    .y2_2              0.000                           `\
`#>    .y2_3              0.000                           `\
`#>    .y2_4              0.000`

### OpenMx: Structural Equation Model

The same SEM in `OpenMx`, written with the RAM matrices on the wide
data. `A` holds the one-headed arrows (loadings and regressions), from
the variable of the column to the variable of the row; `S` holds the
two-headed arrows (variances and covariances); `M` holds the means; and
`F` picks the observed variables out of all the variables. Each is an
[`OpenMx::mxMatrix()`](https://rdrr.io/pkg/OpenMx/man/mxMatrix.html)
object. An element with a label is free, and an element without one
(`NA`) is fixed at its value, so the zero residual variances,
covariances, and intercepts of the lavaan model are the zeros of the
matrices. The labels are the dynr names, and the starting values are the
population values.

\
`waves`` ``<-`` ``0``:``(``time`` ``-`` ``1``)`\
`y1`` ``<-`` `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"y1_"``, ``waves``)`\
`y2`` ``<-`` `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"y2_"``, ``waves``)`\
`w1`` ``<-`` `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"w1_"``, ``waves``)`\
`w2`` ``<-`` `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"w2_"``, ``waves``)`\
`manifest`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``y1``, ``y2``)`\
`latent`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"eta_1"``, ``"eta_2"``, ``w1``, ``w2``)`\
`variables`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``manifest``, ``latent``)`\
`v`` ``<-`` `[`length`](https://rdrr.io/r/base/length.html)`(``variables``)`\
`square`` ``<-`` `[`list`](https://rdrr.io/r/base/list.html)`(``variables``, ``variables``)`\
`# A: one-headed arrows, from the column variable to the row variable`\
`a_values`` ``<-`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(``data ``=`` ``0``, nrow ``=`` ``v``, ncol ``=`` ``v``, dimnames ``=`` ``square``)`\
`a_labels`` ``<-`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(``data ``=`` ``NA_character_``, nrow ``=`` ``v``, ncol ``=`` ``v``, dimnames ``=`` ``square``)`\
`# S: two-headed arrows`\
`s_values`` ``<-`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(``data ``=`` ``0``, nrow ``=`` ``v``, ncol ``=`` ``v``, dimnames ``=`` ``square``)`\
`s_labels`` ``<-`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(``data ``=`` ``NA_character_``, nrow ``=`` ``v``, ncol ``=`` ``v``, dimnames ``=`` ``square``)`\
`# M: means`\
`m_values`` ``<-`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(`\
`  data ``=`` ``0``,`\
`  nrow ``=`` ``1``,`\
`  ncol ``=`` ``v``,`\
`  dimnames ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(``NULL``, ``variables``)`\
`)`\
`m_labels`` ``<-`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(`\
`  data ``=`` ``NA_character_``,`\
`  nrow ``=`` ``1``,`\
`  ncol ``=`` ``v``,`\
`  dimnames ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(``NULL``, ``variables``)`\
`)`\
`# F: picks the observed variables`\
`f_values`` ``<-`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(`\
`  data ``=`` ``0``,`\
`  nrow ``=`` `[`length`](https://rdrr.io/r/base/length.html)`(``manifest``)``,`\
`  ncol ``=`` ``v``,`\
`  dimnames ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(``manifest``, ``variables``)`\
`)`\
`f_values``[`[`cbind`](https://rdrr.io/r/base/cbind.html)`(``manifest``, ``manifest``)``]`` ``<-`` ``1`\
`# traits: loadings fixed at 1`\
`a_values``[``y1``, ``"eta_1"``]`` ``<-`` ``1`\
`a_values``[``y2``, ``"eta_2"``]`` ``<-`` ``1`\
`# within-person components`\
`a_values``[`[`cbind`](https://rdrr.io/r/base/cbind.html)`(``y1``, ``w1``)``]`` ``<-`` ``1`\
`a_values``[`[`cbind`](https://rdrr.io/r/base/cbind.html)`(``y2``, ``w2``)``]`` ``<-`` ``1`\
`# autoregressive and cross-lagged effects`\
`a_labels``[`[`cbind`](https://rdrr.io/r/base/cbind.html)`(``w1``[``-``1``]``, ``w1``[``-``time``]``)``]`` ``<-`` ``"beta_3_3"`\
`a_values``[`[`cbind`](https://rdrr.io/r/base/cbind.html)`(``w1``[``-``1``]``, ``w1``[``-``time``]``)``]`` ``<-`` ``beta``[``3``, ``3``]`\
`a_labels``[`[`cbind`](https://rdrr.io/r/base/cbind.html)`(``w1``[``-``1``]``, ``w2``[``-``time``]``)``]`` ``<-`` ``"beta_3_4"`\
`a_values``[`[`cbind`](https://rdrr.io/r/base/cbind.html)`(``w1``[``-``1``]``, ``w2``[``-``time``]``)``]`` ``<-`` ``beta``[``3``, ``4``]`\
`a_labels``[`[`cbind`](https://rdrr.io/r/base/cbind.html)`(``w2``[``-``1``]``, ``w1``[``-``time``]``)``]`` ``<-`` ``"beta_4_3"`\
`a_values``[`[`cbind`](https://rdrr.io/r/base/cbind.html)`(``w2``[``-``1``]``, ``w1``[``-``time``]``)``]`` ``<-`` ``beta``[``4``, ``3``]`\
`a_labels``[`[`cbind`](https://rdrr.io/r/base/cbind.html)`(``w2``[``-``1``]``, ``w2``[``-``time``]``)``]`` ``<-`` ``"beta_4_4"`\
`a_values``[`[`cbind`](https://rdrr.io/r/base/cbind.html)`(``w2``[``-``1``]``, ``w2``[``-``time``]``)``]`` ``<-`` ``beta``[``4``, ``4``]`\
`# within-person components at the first occasion`\
`first`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"w1_0"``, ``"w2_0"``)`\
`s_labels``[``first``, ``first``]`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(`\
`  ``"sigma0_3_3"``, ``"sigma0_4_3"``, ``"sigma0_4_3"``, ``"sigma0_4_4"`\
`)`\
`s_values``[``first``, ``first``]`` ``<-`` ``sigma0``[``3``:``4``, ``3``:``4``]`\
`# process noise at later occasions`\
`s_labels``[`[`cbind`](https://rdrr.io/r/base/cbind.html)`(``w1``[``-``1``]``, ``w1``[``-``1``]``)``]`` ``<-`` ``"psi_3_3"`\
`s_values``[`[`cbind`](https://rdrr.io/r/base/cbind.html)`(``w1``[``-``1``]``, ``w1``[``-``1``]``)``]`` ``<-`` ``psi``[``3``, ``3``]`\
`s_labels``[`[`cbind`](https://rdrr.io/r/base/cbind.html)`(``w2``[``-``1``]``, ``w2``[``-``1``]``)``]`` ``<-`` ``"psi_4_4"`\
`s_values``[`[`cbind`](https://rdrr.io/r/base/cbind.html)`(``w2``[``-``1``]``, ``w2``[``-``1``]``)``]`` ``<-`` ``psi``[``4``, ``4``]`\
`s_labels``[`[`cbind`](https://rdrr.io/r/base/cbind.html)`(``w2``[``-``1``]``, ``w1``[``-``1``]``)``]`` ``<-`` ``"psi_4_3"`\
`s_values``[`[`cbind`](https://rdrr.io/r/base/cbind.html)`(``w2``[``-``1``]``, ``w1``[``-``1``]``)``]`` ``<-`` ``psi``[``4``, ``3``]`\
`s_labels``[`[`cbind`](https://rdrr.io/r/base/cbind.html)`(``w1``[``-``1``]``, ``w2``[``-``1``]``)``]`` ``<-`` ``"psi_4_3"`\
`s_values``[`[`cbind`](https://rdrr.io/r/base/cbind.html)`(``w1``[``-``1``]``, ``w2``[``-``1``]``)``]`` ``<-`` ``psi``[``4``, ``3``]`\
`# traits: means, variances, and covariance`\
`traits`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"eta_1"``, ``"eta_2"``)`\
`m_labels``[``1``, ``traits``]`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"mu0_1_1"``, ``"mu0_2_1"``)`\
`m_values``[``1``, ``traits``]`` ``<-`` ``mu0``[``1``:``2``]`\
`s_labels``[``traits``, ``traits``]`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(`\
`  ``"sigma0_1_1"``, ``"sigma0_2_1"``, ``"sigma0_2_1"``, ``"sigma0_2_2"`\
`)`\
`s_values``[``traits``, ``traits``]`` ``<-`` ``sigma0``[``1``:``2``, ``1``:``2``]`\
`mx_a`` ``<-`` ``OpenMx``::`[`mxMatrix`](https://rdrr.io/pkg/OpenMx/man/mxMatrix.html)`(`\
`  type ``=`` ``"Full"``,`\
`  nrow ``=`` ``v``,`\
`  ncol ``=`` ``v``,`\
`  free ``=`` ``!`[`is.na`](https://rdrr.io/r/base/NA.html)`(``a_labels``)``,`\
`  values ``=`` ``a_values``,`\
`  labels ``=`` ``a_labels``,`\
`  dimnames ``=`` ``square``,`\
`  name ``=`` ``"A"`\
`)`\
`mx_s`` ``<-`` ``OpenMx``::`[`mxMatrix`](https://rdrr.io/pkg/OpenMx/man/mxMatrix.html)`(`\
`  type ``=`` ``"Symm"``,`\
`  nrow ``=`` ``v``,`\
`  ncol ``=`` ``v``,`\
`  free ``=`` ``!`[`is.na`](https://rdrr.io/r/base/NA.html)`(``s_labels``)``,`\
`  values ``=`` ``s_values``,`\
`  labels ``=`` ``s_labels``,`\
`  dimnames ``=`` ``square``,`\
`  name ``=`` ``"S"`\
`)`\
`mx_m`` ``<-`` ``OpenMx``::`[`mxMatrix`](https://rdrr.io/pkg/OpenMx/man/mxMatrix.html)`(`\
`  type ``=`` ``"Full"``,`\
`  nrow ``=`` ``1``,`\
`  ncol ``=`` ``v``,`\
`  free ``=`` ``!`[`is.na`](https://rdrr.io/r/base/NA.html)`(``m_labels``)``,`\
`  values ``=`` ``m_values``,`\
`  labels ``=`` ``m_labels``,`\
`  dimnames ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(``NULL``, ``variables``)``,`\
`  name ``=`` ``"M"`\
`)`\
`mx_f`` ``<-`` ``OpenMx``::`[`mxMatrix`](https://rdrr.io/pkg/OpenMx/man/mxMatrix.html)`(`\
`  type ``=`` ``"Full"``,`\
`  nrow ``=`` `[`length`](https://rdrr.io/r/base/length.html)`(``manifest``)``,`\
`  ncol ``=`` ``v``,`\
`  free ``=`` ``FALSE``,`\
`  values ``=`` ``f_values``,`\
`  dimnames ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(``manifest``, ``variables``)``,`\
`  name ``=`` ``"F"`\
`)`\
`mx_sem`` ``<-`` ``OpenMx``::`[`mxModel`](https://rdrr.io/pkg/OpenMx/man/mxModel.html)`(`\
`  name ``=`` ``"ri_clpm_sem"``,`\
`  ``mx_a``,`\
`  ``mx_s``,`\
`  ``mx_m``,`\
`  ``mx_f``,`\
`  ``OpenMx``::`[`mxExpectationRAM`](https://rdrr.io/pkg/OpenMx/man/mxExpectationRAM.html)`(`\
`    A ``=`` ``"A"``,`\
`    S ``=`` ``"S"``,`\
`    F ``=`` ``"F"``,`\
`    M ``=`` ``"M"`\
`  ``)``,`\
`  ``OpenMx``::`[`mxFitFunctionML`](https://rdrr.io/pkg/OpenMx/man/mxFitFunctionML.html)`(``)``,`\
`  ``OpenMx``::`[`mxData`](https://rdrr.io/pkg/OpenMx/man/mxData.html)`(`\
`    observed ``=`` ``data_wide``[``, ``manifest``]``,`\
`    type ``=`` ``"raw"`\
`  ``)`\
`)`

\
`fit_mx_sem`` ``<-`` ``OpenMx``::`[`mxRun`](https://rdrr.io/pkg/OpenMx/man/mxRun.html)`(`\
`  model ``=`` ``mx_sem``,`\
`  silent ``=`` ``TRUE`\
`)`\
[`summary`](https://rdrr.io/r/base/summary.html)`(``fit_mx_sem``)`\
`#> Summary of ri_clpm_sem `\
`#>  `\
`#> free parameters:`\
`#>          name matrix   row   col   Estimate   Std.Error A`\
`#> 1    beta_3_3      A  w1_1  w1_0 0.46892006 0.020362668  `\
`#> 2    beta_4_3      A  w2_1  w1_0 0.06198303 0.016315897  `\
`#> 3    beta_3_4      A  w1_1  w2_0 0.14026396 0.016450872  `\
`#> 4    beta_4_4      A  w2_1  w2_0 0.39576267 0.019520885  `\
`#> 5  sigma0_1_1      S eta_1 eta_1 1.08131252 0.047465335  `\
`#> 6  sigma0_2_1      S eta_1 eta_2 0.53546476 0.035225582  `\
`#> 7  sigma0_2_2      S eta_2 eta_2 1.01370688 0.041819478  `\
`#> 8  sigma0_3_3      S  w1_0  w1_0 0.67612301 0.033514760  `\
`#> 9     psi_3_3      S  w1_1  w1_1 0.49779783 0.010720856  `\
`#> 10 sigma0_4_3      S  w1_0  w2_0 0.21577639 0.023935876  `\
`#> 11 sigma0_4_4      S  w2_0  w2_0 0.64670635 0.029669473  `\
`#> 12    psi_4_3      S  w1_1  w2_1 0.08599355 0.007671534  `\
`#> 13    psi_4_4      S  w2_1  w2_1 0.48061624 0.010366949  `\
`#> 14    mu0_1_1      M     1 eta_1 2.98803211 0.026248424  `\
`#> 15    mu0_2_1      M     1 eta_2 1.99176556 0.024956066  `\
`#> `\
`#> Model Statistics: `\
`#>                |  Parameters  |  Degrees of Freedom  |  Fit (-2lnL units)`\
`#>        Model:             15                  19985              49468.42`\
`#>    Saturated:             65                  19935                    NA`\
`#> Independence:             20                  19980                    NA`\
`#> Number of observations/statistics: 2000/20000`\
`#> `\
`#> Information Criteria: `\
`#>       |  df Penalty  |  Parameters Penalty  |  Sample-Size Adjusted`\
`#> AIC:       9498.416               49498.42                 49498.66`\
`#> BIC:    -102435.620               49582.43                 49534.77`\
`#> To get additional fit indices, see help(mxRefModels)`\
`#> timestamp: 2026-12-16 23:15:11 `\
`#> Wall clock time: 0.03139257 secs `\
`#> optimizer:  SLSQP `\
`#> OpenMx version number: 2.23.3 `\
`#> Need help?  See help(mxSummary)`

## Population Values and Estimates

Each table below puts the population values used to simulate the data
next to the estimates of one method. Bias is the estimate minus the
population value. Because each model is fitted to a single simulated
data set, this is the error of one estimate, not a Monte Carlo bias,
which would average over many replications. The 95% confidence interval
is the Wald interval, \hat{\theta} \pm 1.96 \times \mathrm{SE}, unless
the caption says otherwise, and `Covers` shows whether it contains the
population value. A 95% interval misses its population value by chance
about 1 time in 20, so one interval that misses is not a sign of an
error. In a simulation of 500 data sets of this size, fitted with
`lavaan`, the coverage of the 95% Wald intervals of the 15 parameters
ranged from 0.932 to 0.968. The parameter names are the dynr names in
every table.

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
`population`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(`\
`  mu0_1_1 ``=`` ``mu0``[``1``]``,`\
`  mu0_2_1 ``=`` ``mu0``[``2``]``,`\
`  sigma0_1_1 ``=`` ``sigma0``[``1``, ``1``]``,`\
`  sigma0_2_1 ``=`` ``sigma0``[``2``, ``1``]``,`\
`  sigma0_2_2 ``=`` ``sigma0``[``2``, ``2``]``,`\
`  sigma0_3_3 ``=`` ``sigma0``[``3``, ``3``]``,`\
`  sigma0_4_3 ``=`` ``sigma0``[``4``, ``3``]``,`\
`  sigma0_4_4 ``=`` ``sigma0``[``4``, ``4``]``,`\
`  beta_3_3 ``=`` ``beta``[``3``, ``3``]``,`\
`  beta_3_4 ``=`` ``beta``[``3``, ``4``]``,`\
`  beta_4_3 ``=`` ``beta``[``4``, ``3``]``,`\
`  beta_4_4 ``=`` ``beta``[``4``, ``4``]``,`\
`  psi_3_3 ``=`` ``psi``[``3``, ``3``]``,`\
`  psi_4_3 ``=`` ``psi``[``4``, ``3``]``,`\
`  psi_4_4 ``=`` ``psi``[``4``, ``4``]`\
`)`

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

| Parameter  | Population | Estimate |    SE |   Bias |  2.5% | 97.5% | Covers |
|:-----------|-----------:|---------:|------:|-------:|------:|------:|:-------|
| mu0_1_1    |      3.000 |    2.988 | 0.026 | -0.012 | 2.936 | 3.039 | TRUE   |
| mu0_2_1    |      2.000 |    1.992 | 0.025 | -0.008 | 1.943 | 2.041 | TRUE   |
| sigma0_1_1 |      1.000 |    1.081 | 0.048 |  0.081 | 0.988 | 1.175 | TRUE   |
| sigma0_2_1 |      0.500 |    0.536 | 0.035 |  0.036 | 0.466 | 0.605 | TRUE   |
| sigma0_2_2 |      1.000 |    1.014 | 0.042 |  0.014 | 0.932 | 1.096 | TRUE   |
| sigma0_3_3 |      0.730 |    0.676 | 0.034 | -0.054 | 0.610 | 0.742 | TRUE   |
| sigma0_4_3 |      0.222 |    0.216 | 0.024 | -0.006 | 0.169 | 0.263 | TRUE   |
| sigma0_4_4 |      0.625 |    0.647 | 0.030 |  0.022 | 0.588 | 0.705 | TRUE   |
| beta_3_3   |      0.500 |    0.469 | 0.020 | -0.031 | 0.429 | 0.509 | TRUE   |
| beta_3_4   |      0.150 |    0.140 | 0.016 | -0.010 | 0.108 | 0.172 | TRUE   |
| beta_4_3   |      0.100 |    0.062 | 0.016 | -0.038 | 0.030 | 0.094 | FALSE  |
| beta_4_4   |      0.400 |    0.396 | 0.020 | -0.004 | 0.357 | 0.434 | TRUE   |
| psi_3_3    |      0.500 |    0.498 | 0.011 | -0.002 | 0.477 | 0.519 | TRUE   |
| psi_4_3    |      0.100 |    0.086 | 0.008 | -0.014 | 0.071 | 0.101 | TRUE   |
| psi_4_4    |      0.500 |    0.481 | 0.010 | -0.019 | 0.460 | 0.501 | TRUE   |

Population values and dynr estimates (one simulated data set) {.table}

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

| Parameter  | Population | Estimate |    SE |   Bias |  2.5% | 97.5% | Covers |
|:-----------|-----------:|---------:|------:|-------:|------:|------:|:-------|
| mu0_1_1    |      3.000 |    2.988 | 0.026 | -0.012 | 2.937 | 3.039 | TRUE   |
| mu0_2_1    |      2.000 |    1.992 | 0.025 | -0.008 | 1.943 | 2.041 | TRUE   |
| sigma0_1_1 |      1.000 |    1.081 | 0.047 |  0.081 | 0.988 | 1.174 | TRUE   |
| sigma0_2_1 |      0.500 |    0.535 | 0.035 |  0.035 | 0.466 | 0.604 | TRUE   |
| sigma0_2_2 |      1.000 |    1.014 | 0.042 |  0.014 | 0.932 | 1.096 | TRUE   |
| sigma0_3_3 |      0.730 |    0.676 | 0.034 | -0.054 | 0.610 | 0.742 | TRUE   |
| sigma0_4_3 |      0.222 |    0.216 | 0.024 | -0.006 | 0.169 | 0.263 | TRUE   |
| sigma0_4_4 |      0.625 |    0.647 | 0.030 |  0.022 | 0.589 | 0.705 | TRUE   |
| beta_3_3   |      0.500 |    0.469 | 0.020 | -0.031 | 0.429 | 0.509 | TRUE   |
| beta_3_4   |      0.150 |    0.140 | 0.016 | -0.010 | 0.108 | 0.172 | TRUE   |
| beta_4_3   |      0.100 |    0.062 | 0.016 | -0.038 | 0.030 | 0.094 | FALSE  |
| beta_4_4   |      0.400 |    0.396 | 0.020 | -0.004 | 0.358 | 0.434 | TRUE   |
| psi_3_3    |      0.500 |    0.498 | 0.011 | -0.002 | 0.477 | 0.519 | TRUE   |
| psi_4_3    |      0.100 |    0.086 | 0.008 | -0.014 | 0.071 | 0.101 | TRUE   |
| psi_4_4    |      0.500 |    0.481 | 0.010 | -0.019 | 0.460 | 0.501 | TRUE   |

Population values and OpenMx state space estimates (one simulated data
set) {.table}

### lavaan: Structural Equation Model

\
`pe`` ``<-`` ``lavaan``::`[`parameterEstimates`](https://rdrr.io/pkg/lavaan/man/parameterEstimates.html)`(``fit_lavaan``)`\
`# a label shared by several paths is one parameter`\
`pe`` ``<-`` ``pe``[``pe``$``label`` ``!=`` ``""`` ``&`` ``!`[`duplicated`](https://rdrr.io/r/base/duplicated.html)`(``pe``$``label``)``, ``]`\
`lavaan_est`` ``<-`` ``stats``::`[`setNames`](https://rdrr.io/r/stats/setNames.html)`(``object ``=`` ``pe``$``est``, nm ``=`` ``pe``$``label``)`\
`lavaan_se`` ``<-`` ``stats``::`[`setNames`](https://rdrr.io/r/stats/setNames.html)`(``object ``=`` ``pe``$``se``, nm ``=`` ``pe``$``label``)`\
`knitr``::`[`kable`](https://rdrr.io/pkg/knitr/man/kable.html)`(`\
`  x ``=`` ``EstimatesTable``(`\
`    population ``=`` ``population``,`\
`    estimate ``=`` ``lavaan_est``[`[`names`](https://rdrr.io/r/base/names.html)`(``population``)``]``,`\
`    se ``=`` ``lavaan_se``[`[`names`](https://rdrr.io/r/base/names.html)`(``population``)``]`\
`  ``)``,`\
`  digits ``=`` ``3``,`\
`  caption ``=`` ``"Population values and lavaan estimates (one simulated data set)"`\
`)`

| Parameter  | Population | Estimate |    SE |   Bias |  2.5% | 97.5% | Covers |
|:-----------|-----------:|---------:|------:|-------:|------:|------:|:-------|
| mu0_1_1    |      3.000 |    2.988 | 0.026 | -0.012 | 2.937 | 3.039 | TRUE   |
| mu0_2_1    |      2.000 |    1.992 | 0.025 | -0.008 | 1.943 | 2.041 | TRUE   |
| sigma0_1_1 |      1.000 |    1.081 | 0.047 |  0.081 | 0.988 | 1.174 | TRUE   |
| sigma0_2_1 |      0.500 |    0.535 | 0.035 |  0.035 | 0.467 | 0.604 | TRUE   |
| sigma0_2_2 |      1.000 |    1.014 | 0.042 |  0.014 | 0.932 | 1.095 | TRUE   |
| sigma0_3_3 |      0.730 |    0.676 | 0.034 | -0.054 | 0.610 | 0.743 | TRUE   |
| sigma0_4_3 |      0.222 |    0.216 | 0.024 | -0.006 | 0.168 | 0.263 | TRUE   |
| sigma0_4_4 |      0.625 |    0.647 | 0.030 |  0.022 | 0.588 | 0.705 | TRUE   |
| beta_3_3   |      0.500 |    0.469 | 0.020 | -0.031 | 0.430 | 0.508 | TRUE   |
| beta_3_4   |      0.150 |    0.140 | 0.016 | -0.010 | 0.109 | 0.172 | TRUE   |
| beta_4_3   |      0.100 |    0.062 | 0.016 | -0.038 | 0.031 | 0.093 | FALSE  |
| beta_4_4   |      0.400 |    0.396 | 0.019 | -0.004 | 0.358 | 0.433 | TRUE   |
| psi_3_3    |      0.500 |    0.498 | 0.010 | -0.002 | 0.477 | 0.518 | TRUE   |
| psi_4_3    |      0.100 |    0.086 | 0.007 | -0.014 | 0.071 | 0.101 | TRUE   |
| psi_4_4    |      0.500 |    0.481 | 0.010 | -0.019 | 0.461 | 0.501 | TRUE   |

Population values and lavaan estimates (one simulated data set) {.table}

### OpenMx: Structural Equation Model

\
`mx_sem_est`` ``<-`` ``OpenMx``::`[`omxGetParameters`](https://rdrr.io/pkg/OpenMx/man/omxGetParameters.html)`(``fit_mx_sem``)`\
`mx_sem_se`` ``<-`` ``fit_mx_sem``$``output``$``standardErrors``[``, ``1``]`\
`knitr``::`[`kable`](https://rdrr.io/pkg/knitr/man/kable.html)`(`\
`  x ``=`` ``EstimatesTable``(`\
`    population ``=`` ``population``,`\
`    estimate ``=`` ``mx_sem_est``[`[`names`](https://rdrr.io/r/base/names.html)`(``population``)``]``,`\
`    se ``=`` ``mx_sem_se``[`[`names`](https://rdrr.io/r/base/names.html)`(``population``)``]`\
`  ``)``,`\
`  digits ``=`` ``3``,`\
`  caption ``=`` ``"Population values and OpenMx SEM estimates (one simulated data set)"`\
`)`

| Parameter  | Population | Estimate |    SE |   Bias |  2.5% | 97.5% | Covers |
|:-----------|-----------:|---------:|------:|-------:|------:|------:|:-------|
| mu0_1_1    |      3.000 |    2.988 | 0.026 | -0.012 | 2.937 | 3.039 | TRUE   |
| mu0_2_1    |      2.000 |    1.992 | 0.025 | -0.008 | 1.943 | 2.041 | TRUE   |
| sigma0_1_1 |      1.000 |    1.081 | 0.047 |  0.081 | 0.988 | 1.174 | TRUE   |
| sigma0_2_1 |      0.500 |    0.535 | 0.035 |  0.035 | 0.466 | 0.605 | TRUE   |
| sigma0_2_2 |      1.000 |    1.014 | 0.042 |  0.014 | 0.932 | 1.096 | TRUE   |
| sigma0_3_3 |      0.730 |    0.676 | 0.034 | -0.054 | 0.610 | 0.742 | TRUE   |
| sigma0_4_3 |      0.222 |    0.216 | 0.024 | -0.006 | 0.169 | 0.263 | TRUE   |
| sigma0_4_4 |      0.625 |    0.647 | 0.030 |  0.022 | 0.589 | 0.705 | TRUE   |
| beta_3_3   |      0.500 |    0.469 | 0.020 | -0.031 | 0.429 | 0.509 | TRUE   |
| beta_3_4   |      0.150 |    0.140 | 0.016 | -0.010 | 0.108 | 0.173 | TRUE   |
| beta_4_3   |      0.100 |    0.062 | 0.016 | -0.038 | 0.030 | 0.094 | FALSE  |
| beta_4_4   |      0.400 |    0.396 | 0.020 | -0.004 | 0.358 | 0.434 | TRUE   |
| psi_3_3    |      0.500 |    0.498 | 0.011 | -0.002 | 0.477 | 0.519 | TRUE   |
| psi_4_3    |      0.100 |    0.086 | 0.008 | -0.014 | 0.071 | 0.101 | TRUE   |
| psi_4_4    |      0.500 |    0.481 | 0.010 | -0.019 | 0.460 | 0.501 | TRUE   |

Population values and OpenMx SEM estimates (one simulated data set)
{.table}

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
``     `lavaan`  ```=`` `[`unname`](https://rdrr.io/r/base/unname.html)`(``lavaan_est``[`[`names`](https://rdrr.io/r/base/names.html)`(``population``)``]``)``,`\
``     `OpenMx (SEM)`  ```=`` `[`unname`](https://rdrr.io/r/base/unname.html)`(``mx_sem_est``[`[`names`](https://rdrr.io/r/base/names.html)`(``population``)``]``)``,`\
`    check.names ``=`` ``FALSE`\
`  ``)``,`\
`  digits ``=`` ``3``,`\
`  caption ``=`` ``"Population values and the estimates of every method"`\
`)`

| Parameter  | Population |  dynr | OpenMx (SSM) | lavaan | OpenMx (SEM) |
|:-----------|-----------:|------:|-------------:|-------:|-------------:|
| mu0_1_1    |      3.000 | 2.988 |        2.988 |  2.988 |        2.988 |
| mu0_2_1    |      2.000 | 1.992 |        1.992 |  1.992 |        1.992 |
| sigma0_1_1 |      1.000 | 1.081 |        1.081 |  1.081 |        1.081 |
| sigma0_2_1 |      0.500 | 0.536 |        0.535 |  0.535 |        0.535 |
| sigma0_2_2 |      1.000 | 1.014 |        1.014 |  1.014 |        1.014 |
| sigma0_3_3 |      0.730 | 0.676 |        0.676 |  0.676 |        0.676 |
| sigma0_4_3 |      0.222 | 0.216 |        0.216 |  0.216 |        0.216 |
| sigma0_4_4 |      0.625 | 0.647 |        0.647 |  0.647 |        0.647 |
| beta_3_3   |      0.500 | 0.469 |        0.469 |  0.469 |        0.469 |
| beta_3_4   |      0.150 | 0.140 |        0.140 |  0.140 |        0.140 |
| beta_4_3   |      0.100 | 0.062 |        0.062 |  0.062 |        0.062 |
| beta_4_4   |      0.400 | 0.396 |        0.396 |  0.396 |        0.396 |
| psi_3_3    |      0.500 | 0.498 |        0.498 |  0.498 |        0.498 |
| psi_4_3    |      0.100 | 0.086 |        0.086 |  0.086 |        0.086 |
| psi_4_4    |      0.500 | 0.481 |        0.481 |  0.481 |        0.481 |

Population values and the estimates of every method {.table}

## References

Chow, S.-M., Ho, M. R., Hamaker, E. L., & Dolan, C. V. (2010).
Equivalence and differences between structural equation modeling and
state-space modeling techniques. *Structural Equation Modeling: A
Multidisciplinary Journal*, *17*(2), 303–332.
<https://doi.org/10.1080/10705511003661553>

Hamaker, E. L., Kuiper, R. M., & Grasman, R. P. P. P. (2015). A critique
of the cross-lagged panel model. *Psychological Methods*, *20*(1),
102–116. <https://doi.org/10.1037/a0038889>

Hunter, M. D. (2018). State space modeling in an open source, modular,
structural equation modeling environment. *Structural Equation Modeling:
A Multidisciplinary Journal*, *25*(2), 307–324.
<https://doi.org/10.1080/10705511.2017.1369354>

Mulder, J. D., & Hamaker, E. L. (2021). Three extensions of the random
intercept cross-lagged panel model. *Structural Equation Modeling: A
Multidisciplinary Journal*, *28*(4), 638–648.
<https://doi.org/10.1080/10705511.2020.1784738>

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

Rosseel, Y. (2012). lavaan: An R package for structural equation
modeling. *Journal of Statistical Software*, *48*(2).
<https://doi.org/10.18637/jss.v048.i02>
