# The Latent Curve Model with Structured Residuals

## Overview

The latent curve model with structured residuals (LCM-SR) combines two
ideas (Curran et al., 2014). Take alcohol use and depressive symptoms
measured once a year in adolescents. Each adolescent follows a
straight-line trajectory on each variable, with their own intercept and
slope, as in the linear growth curve model. On each occasion, the
adolescent is also above or below the trajectory, and these deviations,
called the structured residuals, carry over to the next occasion and
affect each other. The growth part describes how individuals differ in
their long-term change; the residual part describes the within-person
dynamics around it, with autoregressive and cross-lagged effects.

The LCM-SR is usually fitted as a structural equation model (SEM). It
can also be written as a state space model by combining the state space
forms of the linear growth curve model and of the vector autoregressive
model: the levels and slopes of the two trajectories and the two
residuals are latent states.

This tutorial does three things:

1.  It writes the LCM-SR as a state space model.
2.  It simulates data from the model with
    [`SimSSMFixed()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMFixed.md).
3.  It fits the model to the simulated data as a state space model with
    `dynr` and `OpenMx` and as a structural equation model (SEM) with
    `lavaan` and `OpenMx`, and compares every set of estimates with the
    values used to simulate the data.

No prior knowledge of state space models is needed. The vignette on the
linear growth curve model explains the growth part in more detail.

## Model

The measurement model is given by \left( \begin{array}{c} Y\_{1\_{i, t}}
\\\\ Y\_{2\_{i, t}} \\\\ \end{array} \right) = \left(
\begin{array}{cccccc} 1 & 0 & 0 & 0 & 1 & 0 \\\\ 0 & 1 & 0 & 0 & 0 & 1
\\\\ \end{array} \right) \left( \begin{array}{c} \eta\_{1\_{i, t}} \\\\
\eta\_{2\_{i, t}} \\\\ \eta\_{3\_{i, t}} \\\\ \eta\_{4\_{i, t}} \\\\
\eta\_{5\_{i, t}} \\\\ \eta\_{6\_{i, t}} \\\\ \end{array} \right) where
Y\_{1\_{i, t}} and Y\_{2\_{i, t}} are the two observed variables at time
t and individual i, \eta\_{1\_{i, t}} and \eta\_{2\_{i, t}} are the
current levels of the two trajectories, \eta\_{3\_{i, t}} and
\eta\_{4\_{i, t}} are their slopes, and \eta\_{5\_{i, t}} and
\eta\_{6\_{i, t}} are the structured residuals.

In words, each observed score is the point on the individual’s
trajectory plus the individual’s deviation from it on that occasion. As
in most applications of the LCM-SR, there is no separate measurement
error.

The dynamic structure is given by \left( \begin{array}{c} \eta\_{1\_{i,
t}} \\\\ \eta\_{2\_{i, t}} \\\\ \eta\_{3\_{i, t}} \\\\ \eta\_{4\_{i, t}}
\\\\ \eta\_{5\_{i, t}} \\\\ \eta\_{6\_{i, t}} \\\\ \end{array} \right) =
\left( \begin{array}{cccccc} 1 & 0 & 1 & 0 & 0 & 0 \\\\ 0 & 1 & 0 & 1 &
0 & 0 \\\\ 0 & 0 & 1 & 0 & 0 & 0 \\\\ 0 & 0 & 0 & 1 & 0 & 0 \\\\ 0 & 0 &
0 & 0 & \beta\_{55} & \beta\_{56} \\\\ 0 & 0 & 0 & 0 & \beta\_{65} &
\beta\_{66} \\\\ \end{array} \right) \left( \begin{array}{c}
\eta\_{1\_{i, t - 1}} \\\\ \eta\_{2\_{i, t - 1}} \\\\ \eta\_{3\_{i, t -
1}} \\\\ \eta\_{4\_{i, t - 1}} \\\\ \eta\_{5\_{i, t - 1}} \\\\
\eta\_{6\_{i, t - 1}} \\\\ \end{array} \right) + \left( \begin{array}{c}
0 \\\\ 0 \\\\ 0 \\\\ 0 \\\\ \zeta\_{5\_{i, t}} \\\\ \zeta\_{6\_{i, t}}
\\\\ \end{array} \right), \quad \mathrm{with} \quad \left(
\begin{array}{c} \zeta\_{5\_{i, t}} \\\\ \zeta\_{6\_{i, t}} \\\\
\end{array} \right) \sim \mathcal{N} \left( \boldsymbol{0}, \left(
\begin{array}{cc} \psi\_{55} & \psi\_{56} \\\\ \psi\_{65} & \psi\_{66}
\\\\ \end{array} \right) \right) .

In words, the first four rows are the linear growth curve model for each
variable: the level at each occasion is the previous level plus the
slope, and the slope stays the same, with no process noise. The last two
rows are a vector autoregressive model for the residuals: \beta\_{55}
and \beta\_{66} are the autoregressive effects, how much of a deviation
from the trajectory carries over to the next occasion, and \beta\_{56}
and \beta\_{65} are the cross-lagged effects: \beta\_{56} is the effect
of a deviation in the second variable on the deviation in the first
variable at the next occasion, and \beta\_{65} the reverse. \psi\_{55},
\psi\_{66}, and \psi\_{56} are the variances and covariance of the new
part of the deviations.

The initial condition holds the means, variances, and covariances of the
intercepts and slopes (the levels at the first occasion are the
intercepts), and the variances and covariance of the residuals at the
first occasion. The residuals have mean zero, because they are
deviations from the trajectories, and are uncorrelated with the
intercepts and slopes.

### Diagrams

![Path diagram of the LCM-SR.](fig-vignettes-lcm-sr-path.png)

Path diagram of the LCM-SR.

The LCM-SR as a path diagram, for the first three occasions (t = 0, 1,
2). The intercepts \eta\_{1} and \eta\_{2} load on every occasion with a
loading of 1, and the slopes \eta\_{3} and \eta\_{4} with loadings 0, 1,
2, \ldots. The structured residuals \eta\_{5} and \eta\_{6} carry the
dynamics: the horizontal arrows are the autoregressive effects and the
diagonal arrows the cross-lagged effects. \zeta\_{5} and \zeta\_{6} are
the new parts of the residuals on each occasion, with variances
\psi\_{55} and \psi\_{66} and covariance \psi\_{56}; \sigma\_{55},
\sigma\_{66}, and \sigma\_{56} are the variances and covariance of the
structured residuals at t = 0. A loop on a variable is its variance and
a curved two-headed arrow a covariance. The intercepts and slopes have
means (the arrows from the triangles (the constant 1)), variances
\sigma\_{11} to \sigma\_{44}, and all six covariances.

![State space form of the LCM-SR.](fig-vignettes-lcm-sr-ssm.png)

State space form of the LCM-SR.

The same model in state space form, for the first three occasions, with
every element of the state drawn. In the state space form, \eta\_{1, t}
and \eta\_{2, t} are the current levels of the trajectories (the
intercepts at t = 0): the transition adds the slope to the level at each
occasion, and the slopes are states with a transition of 1, so \eta\_{3,
t} = \eta\_{3} and \eta\_{4, t} = \eta\_{4} for all t. Each observed
variable Y\_{j, t} is its level plus its structured residual, both with
a loading of 1. Only the structured residuals \eta\_{5, t} and \eta\_{6,
t} receive process noise, from t = 1 on. At t = 0, the initial condition
\boldsymbol{\eta}\_{0} \sim \mathcal{N} \left( \boldsymbol{\mu}\_{0},
\boldsymbol{\Sigma}\_{0} \right) gives the means (the arrows from the
triangles (the constant 1)) and the variances and covariances at t = 0:
the intercepts and slopes all covary, and the structured residuals
covary with each other but not with the growth part. In matrix form, all
the latent variables at one occasion form the state vector
\boldsymbol{\eta}\_{t}, and all the observed variables form
\boldsymbol{y}\_{t}: \boldsymbol{\beta} carries the state from one
occasion to the next, \boldsymbol{\Lambda} maps the state to the
observed variables, and \boldsymbol{\Psi} is the covariance matrix of
the process noise \boldsymbol{\zeta}\_{t}.
[`SimSSMFixed()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMFixed.md)
takes `beta`, `lambda`, `mu0`, and the Cholesky factors of
\boldsymbol{\Psi} and \boldsymbol{\Sigma}\_{0} (`psi_l` and `sigma0_l`);
`theta_l` is a matrix of zeros.

## Data Generation

### Notation

Let t = 5 be the number of time points and n = 500 be the number of
individuals.

Let the means and the covariance matrix of the intercepts and slopes, in
the order intercept 1, intercept 2, slope 1, and slope 2, be

\left( \begin{array}{c} 2 \\\\ 1 \\\\ 0.5 \\\\ 0.3 \\\\ \end{array}
\right) \quad \mathrm{and,} \quad \left( \begin{array}{cccc} 1 & 0.4 &
0.1 & 0.05 \\\\ 0.4 & 1 & 0.05 & 0.1 \\\\ 0.1 & 0.05 & 0.1 & 0.03 \\\\
0.05 & 0.1 & 0.03 & 0.1 \\\\ \end{array} \right) .

Let the autoregressive and cross-lagged effects of the residuals and
their process noise covariance matrix be

\left( \begin{array}{cc} \beta\_{55} & \beta\_{56} \\\\ \beta\_{65} &
\beta\_{66} \\\\ \end{array} \right) = \left( \begin{array}{cc} 0.4 &
0.1 \\\\ 0.15 & 0.3 \\\\ \end{array} \right) \quad \mathrm{and,} \quad
\left( \begin{array}{cc} \psi\_{55} & \psi\_{56} \\\\ \psi\_{65} &
\psi\_{66} \\\\ \end{array} \right) = \left( \begin{array}{cc} 0.4 & 0.1
\\\\ 0.1 & 0.4 \\\\ \end{array} \right) .

The residuals start from their stationary distribution: their covariance
matrix at the first occasion is the one they keep at every later
occasion, computed with
[`SSMCovEta()`](https://jeksterslab.github.io/simStateSpace/reference/SSMCovEta.md),

\left( \begin{array}{cc} \sigma\_{55} & \sigma\_{56} \\\\ \sigma\_{65} &
\sigma\_{66} \\\\ \end{array} \right) = \left( \begin{array}{cc} 0.498 &
0.166 \\\\ 0.166 & 0.468 \\\\ \end{array} \right) .

### R Function Arguments

The simulation functions take covariance matrices as lower triangular
Cholesky factors (the arguments ending in `_l`). Because the intercepts
and slopes have no process noise and there is no measurement error,
`psi` and `theta` have rows and columns of zeros, and their Cholesky
factors are built block by block.

\
`n`\
`#> [1] 500`\
`time`\
`#> [1] 5`\
`mu0`\
`#> [1] 2.0 1.0 0.5 0.3 0.0 0.0`\
`sigma0`\
`#>      [,1] [,2] [,3] [,4]      [,5]      [,6]`\
`#> [1,] 1.00 0.40 0.10 0.05 0.0000000 0.0000000`\
`#> [2,] 0.40 1.00 0.05 0.10 0.0000000 0.0000000`\
`#> [3,] 0.10 0.05 0.10 0.03 0.0000000 0.0000000`\
`#> [4,] 0.05 0.10 0.03 0.10 0.0000000 0.0000000`\
`#> [5,] 0.00 0.00 0.00 0.00 0.4976100 0.1663655`\
`#> [6,] 0.00 0.00 0.00 0.00 0.1663655 0.4683177`\
`sigma0_l`` ``# sigma0_l <- t(chol(sigma0))`\
`#>      [,1]       [,2]      [,3]     [,4]      [,5]      [,6]`\
`#> [1,] 1.00 0.00000000 0.0000000 0.000000 0.0000000 0.0000000`\
`#> [2,] 0.40 0.91651514 0.0000000 0.000000 0.0000000 0.0000000`\
`#> [3,] 0.10 0.01091089 0.2998015 0.000000 0.0000000 0.0000000`\
`#> [4,] 0.05 0.08728716 0.0802118 0.288872 0.0000000 0.0000000`\
`#> [5,] 0.00 0.00000000 0.0000000 0.000000 0.7054148 0.0000000`\
`#> [6,] 0.00 0.00000000 0.0000000 0.000000 0.2358406 0.6424149`\
`alpha`\
`#> [1] 0 0 0 0 0 0`\
`beta`\
`#>      [,1] [,2] [,3] [,4] [,5] [,6]`\
`#> [1,]    1    0    1    0 0.00  0.0`\
`#> [2,]    0    1    0    1 0.00  0.0`\
`#> [3,]    0    0    1    0 0.00  0.0`\
`#> [4,]    0    0    0    1 0.00  0.0`\
`#> [5,]    0    0    0    0 0.40  0.1`\
`#> [6,]    0    0    0    0 0.15  0.3`\
`psi`\
`#>      [,1] [,2] [,3] [,4] [,5] [,6]`\
`#> [1,]    0    0    0    0  0.0  0.0`\
`#> [2,]    0    0    0    0  0.0  0.0`\
`#> [3,]    0    0    0    0  0.0  0.0`\
`#> [4,]    0    0    0    0  0.0  0.0`\
`#> [5,]    0    0    0    0  0.4  0.1`\
`#> [6,]    0    0    0    0  0.1  0.4`\
`psi_l`\
`#>      [,1] [,2] [,3] [,4]      [,5]      [,6]`\
`#> [1,]    0    0    0    0 0.0000000 0.0000000`\
`#> [2,]    0    0    0    0 0.0000000 0.0000000`\
`#> [3,]    0    0    0    0 0.0000000 0.0000000`\
`#> [4,]    0    0    0    0 0.0000000 0.0000000`\
`#> [5,]    0    0    0    0 0.6324555 0.0000000`\
`#> [6,]    0    0    0    0 0.1581139 0.6123724`\
`nu`\
`#> [1] 0 0`\
`lambda`\
`#>      [,1] [,2] [,3] [,4] [,5] [,6]`\
`#> [1,]    1    0    0    0    1    0`\
`#> [2,]    0    1    0    0    0    1`\
`theta`\
`#>      [,1] [,2]`\
`#> [1,]    0    0`\
`#> [2,]    0    0`\
`theta_l`\
`#>      [,1] [,2]`\
`#> [1,]    0    0`\
`#> [2,]    0    0`

### Visualizing the Dynamics Without Process Noise (n = 5 with Different Initial Condition)

Without process noise, the residuals shrink toward zero, so each
trajectory approaches the individual’s straight line.

![](fig-vignettes-lcm-sr-no-error-lcm-sr-1.png)![](fig-vignettes-lcm-sr-no-error-lcm-sr-2.png)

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
`#>   id time          y1         y2`\
`#> 1  1    0  2.37388906 -0.1726676`\
`#> 2  1    1  3.28150344  0.5992761`\
`#> 3  1    2  3.16895848  0.5420004`\
`#> 4  1    3  2.71113187  0.5169754`\
`#> 5  1    4  3.48742737  1.2647509`\
`#> 6  2    0 -0.01604581 -0.1810905`\
[`summary`](https://rdrr.io/r/base/summary.html)`(``data``)`\
`#>        id             time         y1               y2         `\
`#>  Min.   :  1.0   Min.   :0   Min.   :-1.773   Min.   :-4.1925  `\
`#>  1st Qu.:125.8   1st Qu.:1   1st Qu.: 1.740   1st Qu.: 0.4788  `\
`#>  Median :250.5   Median :2   Median : 2.777   Median : 1.4224  `\
`#>  Mean   :250.5   Mean   :2   Mean   : 2.873   Mean   : 1.5359  `\
`#>  3rd Qu.:375.2   3rd Qu.:3   3rd Qu.: 3.954   3rd Qu.: 2.5580  `\
`#>  Max.   :500.0   Max.   :4   Max.   : 8.973   Max.   : 7.9739`\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``sim``)`

![](fig-vignettes-lcm-sr-error-lcm-sr-1.png)![](fig-vignettes-lcm-sr-error-lcm-sr-2.png)

### The Same Matrices from `LCMSR2SSM()`

[`LCMSR2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/LCMSR2SSM.md)
builds the state space matrices above from the parameters of the model:
the means and covariance matrix of the intercepts and slopes and the
parameters of the structured residuals. It returns the arguments of
[`SimSSMFixed()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMFixed.md),
the names of the states, and which states carry the lagged effects
(`dynamic`).

\
`ssm`` ``<-`` `[`LCMSR2SSM`](https://jeksterslab.github.io/simStateSpace/reference/LCMSR2SSM.md)`(`\
`  mu_growth ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``2``, ``1``, ``0.5``, ``0.3``)``,`\
`  sigma_growth_l ``=`` `[`t`](https://rdrr.io/r/base/t.html)`(`\
`    `[`chol`](https://rdrr.io/r/base/chol.html)`(`\
`      `[`matrix`](https://rdrr.io/r/base/matrix.html)`(`\
`        data ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(`\
`          ``1.00``, ``0.40``, ``0.10``, ``0.05``,`\
`          ``0.40``, ``1.00``, ``0.05``, ``0.10``,`\
`          ``0.10``, ``0.05``, ``0.10``, ``0.03``,`\
`          ``0.05``, ``0.10``, ``0.03``, ``0.10`\
`        ``)``,`\
`        nrow ``=`` ``4`\
`      ``)`\
`    ``)`\
`  ``)``,`\
`  beta ``=`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(``data ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0.40``, ``0.15``, ``0.10``, ``0.30``)``, nrow ``=`` ``2``)``,`\
`  psi_l ``=`` `[`t`](https://rdrr.io/r/base/t.html)`(`[`chol`](https://rdrr.io/r/base/chol.html)`(`[`matrix`](https://rdrr.io/r/base/matrix.html)`(``data ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0.4``, ``0.1``, ``0.1``, ``0.4``)``, nrow ``=`` ``2``)``)``)`\
`)`\
`ssm`\
`#> `\
`#> State space form of the model: lcmsr `\
`#> `\
`#> States: level_1, level_2, slope_1, slope_2, residual_1, residual_2 `\
`#> Dynamic states: residual_1, residual_2 `\
`#> `\
`#> mu0`\
`#>    level_1    level_2    slope_1    slope_2 residual_1 residual_2 `\
`#>        2.0        1.0        0.5        0.3        0.0        0.0 `\
`#> `\
`#> sigma0_l`\
`#>            level_1 level_2 slope_1 slope_2 residual_1 residual_2`\
`#> level_1       1.00  0.0000  0.0000  0.0000     0.0000     0.0000`\
`#> level_2       0.40  0.9165  0.0000  0.0000     0.0000     0.0000`\
`#> slope_1       0.10  0.0109  0.2998  0.0000     0.0000     0.0000`\
`#> slope_2       0.05  0.0873  0.0802  0.2889     0.0000     0.0000`\
`#> residual_1    0.00  0.0000  0.0000  0.0000     0.7054     0.0000`\
`#> residual_2    0.00  0.0000  0.0000  0.0000     0.2358     0.6424`\
`#> `\
`#> alpha`\
`#>    level_1    level_2    slope_1    slope_2 residual_1 residual_2 `\
`#>          0          0          0          0          0          0 `\
`#> `\
`#> beta`\
`#>            level_1 level_2 slope_1 slope_2 residual_1 residual_2`\
`#> level_1          1       0       1       0       0.00        0.0`\
`#> level_2          0       1       0       1       0.00        0.0`\
`#> slope_1          0       0       1       0       0.00        0.0`\
`#> slope_2          0       0       0       1       0.00        0.0`\
`#> residual_1       0       0       0       0       0.40        0.1`\
`#> residual_2       0       0       0       0       0.15        0.3`\
`#> `\
`#> psi_l`\
`#>            level_1 level_2 slope_1 slope_2 residual_1 residual_2`\
`#> level_1          0       0       0       0     0.0000     0.0000`\
`#> level_2          0       0       0       0     0.0000     0.0000`\
`#> slope_1          0       0       0       0     0.0000     0.0000`\
`#> slope_2          0       0       0       0     0.0000     0.0000`\
`#> residual_1       0       0       0       0     0.6325     0.0000`\
`#> residual_2       0       0       0       0     0.1581     0.6124`\
`#> `\
`#> nu`\
`#> y_1 y_2 `\
`#>   0   0 `\
`#> `\
`#> lambda`\
`#>     level_1 level_2 slope_1 slope_2 residual_1 residual_2`\
`#> y_1       1       0       0       0          1          0`\
`#> y_2       0       1       0       0          0          1`\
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

[`SimSSMLCMSR()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMLCMSR.md)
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
and the noise. Each parameter gets a name (for example, `beta_5_6` for
\beta\_{56}), and the same name used in two places means one shared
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

The means, variances, and covariances of the intercepts and slopes, and
the variances and covariance of the residuals at the first occasion, are
estimated. The means of the residuals and their covariances with the
intercepts and slopes are fixed at zero.

\
`params_sigma0`` ``<-`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(``data ``=`` ``"fixed"``, nrow ``=`` ``p``, ncol ``=`` ``p``)`\
`params_sigma0``[``1``:``4``, ``1``:``4``]`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(`\
`  ``"sigma0_1_1"``, ``"sigma0_2_1"``, ``"sigma0_3_1"``, ``"sigma0_4_1"``,`\
`  ``"sigma0_2_1"``, ``"sigma0_2_2"``, ``"sigma0_3_2"``, ``"sigma0_4_2"``,`\
`  ``"sigma0_3_1"``, ``"sigma0_3_2"``, ``"sigma0_3_3"``, ``"sigma0_4_3"``,`\
`  ``"sigma0_4_1"``, ``"sigma0_4_2"``, ``"sigma0_4_3"``, ``"sigma0_4_4"`\
`)`\
`params_sigma0``[``5``:``6``, ``5``:``6``]`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(`\
`  ``"sigma0_5_5"``, ``"sigma0_6_5"``,`\
`  ``"sigma0_6_5"``, ``"sigma0_6_6"`\
`)`\
`params_sigma0`\
`#>      [,1]         [,2]         [,3]         [,4]         [,5]        `\
`#> [1,] "sigma0_1_1" "sigma0_2_1" "sigma0_3_1" "sigma0_4_1" "fixed"     `\
`#> [2,] "sigma0_2_1" "sigma0_2_2" "sigma0_3_2" "sigma0_4_2" "fixed"     `\
`#> [3,] "sigma0_3_1" "sigma0_3_2" "sigma0_3_3" "sigma0_4_3" "fixed"     `\
`#> [4,] "sigma0_4_1" "sigma0_4_2" "sigma0_4_3" "sigma0_4_4" "fixed"     `\
`#> [5,] "fixed"      "fixed"      "fixed"      "fixed"      "sigma0_5_5"`\
`#> [6,] "fixed"      "fixed"      "fixed"      "fixed"      "sigma0_6_5"`\
`#>      [,6]        `\
`#> [1,] "fixed"     `\
`#> [2,] "fixed"     `\
`#> [3,] "fixed"     `\
`#> [4,] "fixed"     `\
`#> [5,] "sigma0_6_5"`\
`#> [6,] "sigma0_6_6"`\
`dynr_initial`` ``<-`` ``dynr``::`[`prep.initial`](https://rdrr.io/pkg/dynr/man/prep.initial.html)`(`\
`  values.inistate ``=`` ``mu0``,`\
`  params.inistate ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(`\
`    ``"mu0_1_1"``, ``"mu0_2_1"``, ``"mu0_3_1"``, ``"mu0_4_1"``, ``"fixed"``, ``"fixed"`\
`  ``)``,`\
`  values.inicov ``=`` ``sigma0``,`\
`  params.inicov ``=`` ``params_sigma0`\
`)`

#### Prepare Measurement Model

The loadings are fixed.

\
`dynr_measurement`` ``<-`` ``dynr``::`[`prep.measurement`](https://rdrr.io/pkg/dynr/man/prep.measurement.html)`(`\
`  values.load ``=`` ``lambda``,`\
`  params.load ``=`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(``data ``=`` ``"fixed"``, nrow ``=`` ``2``, ncol ``=`` ``6``)``,`\
`  state.names ``=`` `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"eta_"``, ``1``:``6``)``,`\
`  obs.names ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"y1"``, ``"y2"``)`\
`)`

#### Prepare Dynamic Process

The first four formulas are the growth part, with no free parameters;
the last two are the residual dynamics.

\
`dynr_dynamics`` ``<-`` ``dynr``::`[`prep.formulaDynamics`](https://rdrr.io/pkg/dynr/man/prep.formulaDynamics.html)`(`\
`  formula ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(`\
`    ``eta_1`` ``~`` ``eta_1`` ``+`` ``eta_3``,`\
`    ``eta_2`` ``~`` ``eta_2`` ``+`` ``eta_4``,`\
`    ``eta_3`` ``~`` ``eta_3``,`\
`    ``eta_4`` ``~`` ``eta_4``,`\
`    ``eta_5`` ``~`` ``beta_5_5`` ``*`` ``eta_5`` ``+`` ``beta_5_6`` ``*`` ``eta_6``,`\
`    ``eta_6`` ``~`` ``beta_6_5`` ``*`` ``eta_5`` ``+`` ``beta_6_6`` ``*`` ``eta_6`\
`  ``)``,`\
`  startval ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(`\
`    beta_5_5 ``=`` ``beta``[``5``, ``5``]``, beta_5_6 ``=`` ``beta``[``5``, ``6``]``,`\
`    beta_6_5 ``=`` ``beta``[``6``, ``5``]``, beta_6_6 ``=`` ``beta``[``6``, ``6``]`\
`  ``)``,`\
`  isContinuousTime ``=`` ``FALSE`\
`)`

#### Prepare Process Noise

Only the residuals have process noise. The measurement error is fixed at
zero.

\
`params_psi`` ``<-`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(``data ``=`` ``"fixed"``, nrow ``=`` ``p``, ncol ``=`` ``p``)`\
`params_psi``[``5``:``6``, ``5``:``6``]`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(`\
`  ``"psi_5_5"``, ``"psi_6_5"``,`\
`  ``"psi_6_5"``, ``"psi_6_6"`\
`)`\
`dynr_noise`` ``<-`` ``dynr``::`[`prep.noise`](https://rdrr.io/pkg/dynr/man/prep.noise.html)`(`\
`  values.latent ``=`` ``psi``,`\
`  params.latent ``=`` ``params_psi``,`\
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
`  outfile ``=`` ``"lcm-sr.c"`\
`)`

The plot below shows the model equations with the parameter names.

![](fig-vignettes-lcm-sr-model-lcm-sr-1.png)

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
`#> Original fitted parameters:  0.4325546 0.09871565 0.1557158 0.3384912 `\
`#> -0.9202111 0.2355378 -0.9602886 1.877276 0.900198 0.4938844 0.3163252 -0.139689 `\
`#> 0.3785376 0.0913007 0.02773332 -0.3139864 0.01134268 0.1208569 -2.486606 `\
`#> 0.1955897 -2.57786 -0.6867874 0.4438549 -0.7336663 `\
`#> `\
`#> Transformed fitted parameters:  0.4325546 0.09871565 0.1557158 0.3384912 `\
`#> 0.3984349 0.09384648 0.4048868 1.877276 0.900198 0.4938844 0.3163252 0.8696286 `\
`#> 0.3291871 0.07939771 0.02411769 0.8551386 0.03834117 0.09741888 0.09053492 `\
`#> 0.01947487 0.0904581 0.50319 0.2233433 0.5792775 `\
`#> `\
`#> Doing end processing`\
`#> Successful trial`\
`#> Total Time: 20.81434 `\
`#> Backend Time: 20.46443`

\
`# keep the dynr model for the refit in All Methods`\
`dynr_model`` ``<-`` ``model`

#### Summary

The summary lists each estimate with its standard error, t value,
confidence interval, and p value.

\
[`summary`](https://rdrr.io/r/base/summary.html)`(``results``)`\
`#> Coefficients:`\
`#>               Estimate  Std. Error t value    ci.lower    ci.upper`\
`#> beta_5_5    0.43255461  0.06680303   6.475  0.30162308  0.56348614`\
`#> beta_5_6    0.09871565  0.04697876   2.101  0.00663897  0.19079232`\
`#> beta_6_5    0.15571576  0.05242292   2.970  0.05296872  0.25846280`\
`#> beta_6_6    0.33849122  0.06155468   5.499  0.21784626  0.45913619`\
`#> psi_5_5     0.39843494  0.02608117  15.277  0.34731678  0.44955310`\
`#> psi_6_5     0.09384648  0.01920824   4.886  0.05619903  0.13149394`\
`#> psi_6_6     0.40488678  0.02562683  15.799  0.35465912  0.45511445`\
`#> mu0_1_1     1.87727557  0.05143243  36.500  1.77646987  1.97808128`\
`#> mu0_2_1     0.90019804  0.05162742  17.436  0.79901016  1.00138592`\
`#> mu0_3_1     0.49388439  0.01729112  28.563  0.45999442  0.52777435`\
`#> mu0_4_1     0.31632521  0.01743141  18.147  0.28216028  0.35049015`\
`#> sigma0_1_1  0.86962863  0.14760749   5.891  0.58032326  1.15893400`\
`#> sigma0_2_1  0.32918709  0.11813154   2.787  0.09765353  0.56072066`\
`#> sigma0_3_1  0.07939771  0.03214874   2.470  0.01638733  0.14240809`\
`#> sigma0_4_1  0.02411769  0.02867463   0.841 -0.03208357  0.08031894`\
`#> sigma0_2_2  0.85513864  0.13961723   6.125  0.58149389  1.12878339`\
`#> sigma0_3_2  0.03834117  0.02850608   1.345 -0.01752971  0.09421205`\
`#> sigma0_4_2  0.09741888  0.03155870   3.087  0.03556497  0.15927280`\
`#> sigma0_3_3  0.09053492  0.01307948   6.922  0.06489962  0.11617022`\
`#> sigma0_4_3  0.01947487  0.00992891   1.961  0.00001456  0.03893518`\
`#> sigma0_4_4  0.09045810  0.01284523   7.042  0.06528191  0.11563430`\
`#> sigma0_5_5  0.50319004  0.13088997   3.844  0.24665042  0.75972966`\
`#> sigma0_6_5  0.22334334  0.10657331   2.096  0.01446349  0.43222320`\
`#> sigma0_6_6  0.57927745  0.12313348   4.704  0.33794026  0.82061464`\
`#>                        Pr(>|t|)    `\
`#> beta_5_5   < 0.0000000000000002 ***`\
`#> beta_5_6                0.01786 *  `\
`#> beta_6_5                0.00150 ** `\
`#> beta_6_6   < 0.0000000000000002 ***`\
`#> psi_5_5    < 0.0000000000000002 ***`\
`#> psi_6_5    < 0.0000000000000002 ***`\
`#> psi_6_6    < 0.0000000000000002 ***`\
`#> mu0_1_1    < 0.0000000000000002 ***`\
`#> mu0_2_1    < 0.0000000000000002 ***`\
`#> mu0_3_1    < 0.0000000000000002 ***`\
`#> mu0_4_1    < 0.0000000000000002 ***`\
`#> sigma0_1_1 < 0.0000000000000002 ***`\
`#> sigma0_2_1              0.00268 ** `\
`#> sigma0_3_1              0.00679 ** `\
`#> sigma0_4_1              0.20019    `\
`#> sigma0_2_2 < 0.0000000000000002 ***`\
`#> sigma0_3_2              0.08937 .  `\
`#> sigma0_4_2              0.00102 ** `\
`#> sigma0_3_3 < 0.0000000000000002 ***`\
`#> sigma0_4_3              0.02497 *  `\
`#> sigma0_4_4 < 0.0000000000000002 ***`\
`#> sigma0_5_5              0.00006 ***`\
`#> sigma0_6_5              0.01811 *  `\
`#> sigma0_6_6 < 0.0000000000000002 ***`\
`#> ---`\
`#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1`\
`#> `\
`#> -2 log-likelihood value at convergence = 12609.24`\
`#> AIC = 12657.24`\
`#> BIC = 12797.01`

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

The matrices of the model, with the dynr labels (`params_sigma0` and
`params_psi` are the label matrices made for dynr). There is no
measurement error (`R` is zero).

\
`observed`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"y1"``, ``"y2"``)`\
`states`` ``<-`` `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"eta_"``, ``1``:``6``)`\
`labels_beta`` ``<-`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(``data ``=`` ``NA_character_``, nrow ``=`` ``6``, ncol ``=`` ``6``)`\
`labels_beta``[``5``:``6``, ``5``:``6``]`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"beta_5_5"``, ``"beta_6_5"``, ``"beta_5_6"``, ``"beta_6_6"``)`\
`# the dynr label matrices, with NA for a fixed element`\
`labels_psi`` ``<-`` ``params_psi`\
`labels_psi``[``labels_psi`` ``==`` ``"fixed"``]`` ``<-`` ``NA`\
`labels_sigma0`` ``<-`` ``params_sigma0`\
`labels_sigma0``[``labels_sigma0`` ``==`` ``"fixed"``]`` ``<-`` ``NA`\
`mx_a`` ``<-`` ``OpenMx``::`[`mxMatrix`](https://rdrr.io/pkg/OpenMx/man/mxMatrix.html)`(`\
`  type ``=`` ``"Full"``,`\
`  nrow ``=`` ``6``,`\
`  ncol ``=`` ``6``,`\
`  free ``=`` ``!`[`is.na`](https://rdrr.io/r/base/NA.html)`(``labels_beta``)``,`\
`  values ``=`` ``beta``,`\
`  labels ``=`` ``labels_beta``,`\
`  name ``=`` ``"A"`\
`)`\
`mx_b`` ``<-`` ``OpenMx``::`[`mxMatrix`](https://rdrr.io/pkg/OpenMx/man/mxMatrix.html)`(`\
`  type ``=`` ``"Full"``,`\
`  nrow ``=`` ``6``,`\
`  ncol ``=`` ``1``,`\
`  free ``=`` ``FALSE``,`\
`  values ``=`` ``alpha``,`\
`  name ``=`` ``"B"`\
`)`\
`mx_c`` ``<-`` ``OpenMx``::`[`mxMatrix`](https://rdrr.io/pkg/OpenMx/man/mxMatrix.html)`(`\
`  type ``=`` ``"Full"``,`\
`  nrow ``=`` ``2``,`\
`  ncol ``=`` ``6``,`\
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
`  nrow ``=`` ``6``,`\
`  ncol ``=`` ``6``,`\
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
`  nrow ``=`` ``6``,`\
`  ncol ``=`` ``1``,`\
`  free ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``TRUE``, ``TRUE``, ``TRUE``, ``TRUE``, ``FALSE``, ``FALSE``)``,`\
`  values ``=`` ``mu0``,`\
`  labels ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"mu0_1_1"``, ``"mu0_2_1"``, ``"mu0_3_1"``, ``"mu0_4_1"``, ``NA``, ``NA``)``,`\
`  name ``=`` ``"mu0"`\
`)`\
`mx_sigma0`` ``<-`` ``OpenMx``::`[`mxMatrix`](https://rdrr.io/pkg/OpenMx/man/mxMatrix.html)`(`\
`  type ``=`` ``"Full"``,`\
`  nrow ``=`` ``6``,`\
`  ncol ``=`` ``6``,`\
`  free ``=`` ``!`[`is.na`](https://rdrr.io/r/base/NA.html)`(``labels_sigma0``)``,`\
`  values ``=`` ``sigma0``,`\
`  labels ``=`` ``labels_sigma0``,`\
`  name ``=`` ``"sigma0"`\
`)`

Each individual gets a group. Every group has the same expectation,
whose matrices are those of the parent model (`lcm_sr.A`, and so on),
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
  A = "lcm_sr.A",
  B = "lcm_sr.B",
  C = "lcm_sr.C",
  D = "lcm_sr.D",
  Q = "lcm_sr.Q",
  R = "lcm_sr.R",
  x0 = "lcm_sr.x0",
  P0 = "lcm_sr.P0",
  u = "lcm_sr.u"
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
  name = "lcm_sr",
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
Fit attempt 0, fit=12609.2368298467, new current best! (was 12628.3255797193)
                                                                             
#> 
#>  Solution found!  Final fit=12609.237 (started at 12628.326)  (1 attempt(s): 1 valid, 0 errors)
summary(fit_mx_ssm)
#> Summary of lcm_sr 
#>  
#> free parameters:
#>          name matrix row col   Estimate   Std.Error A
#> 1    beta_5_5      A   5   5 0.43325216 0.066548812  
#> 2    beta_6_5      A   6   5 0.15647526 0.052277944  
#> 3    beta_5_6      A   5   6 0.09942454 0.046867707  
#> 4    beta_6_6      A   6   6 0.33925792 0.061454483  
#> 5     psi_5_5      Q   5   5 0.39873654 0.026037248  
#> 6     psi_6_5      Q   6   5 0.09416597 0.019198450  
#> 7     psi_6_6      Q   6   6 0.40523007 0.025633837  
#> 8     mu0_1_1    mu0   1   1 1.87733281 0.051430882  
#> 9     mu0_2_1    mu0   2   1 0.90025001 0.051614983  
#> 10    mu0_3_1    mu0   3   1 0.49395109 0.017289482  
#> 11    mu0_4_1    mu0   4   1 0.31639531 0.017431325  
#> 12 sigma0_1_1 sigma0   1   1 0.86756235 0.146705064  
#> 13 sigma0_2_1 sigma0   2   1 0.32712418 0.117590012  
#> 14 sigma0_3_1 sigma0   3   1 0.07984164 0.031967224  
#> 15 sigma0_4_1 sigma0   4   1 0.02457567 0.028579434  
#> 16 sigma0_2_2 sigma0   2   2 0.85296208 0.139297061  
#> 17 sigma0_3_2 sigma0   3   2 0.03881460 0.028404067  
#> 18 sigma0_4_2 sigma0   4   2 0.09792767 0.031525267  
#> 19 sigma0_3_3 sigma0   3   3 0.09039945 0.013010982  
#> 20 sigma0_4_3 sigma0   4   3 0.01933410 0.009869388  
#> 21 sigma0_4_4 sigma0   4   4 0.09031000 0.012813291  
#> 22 sigma0_5_5 sigma0   5   5 0.50518999 0.130080614  
#> 23 sigma0_6_5 sigma0   6   5 0.22539096 0.106266963  
#> 24 sigma0_6_6 sigma0   6   6 0.58143741 0.123250035  
#> 
#> Model Statistics: 
#>                |  Parameters  |  Degrees of Freedom  |  Fit (-2lnL units)
#>        Model:             24                   4976              12609.24
#>    Saturated:             NA                     NA                    NA
#> Independence:             NA                     NA                    NA
#> Number of observations/statistics: 2500/5000
#> 
#> Information Criteria: 
#>       |  df Penalty  |  Parameters Penalty  |  Sample-Size Adjusted
#> AIC:       2657.237               12657.24                 12657.72
#> BIC:     -26323.216               12797.01                 12720.76
#> To get additional fit indices, see help(mxRefModels)
#> timestamp: 2026-12-14 19:50:33 
#> Wall clock time: 12.80338 secs 
#> optimizer:  SLSQP 
#> OpenMx version number: 2.23.3 
#> Need help?  See help(mxSummary)
```

### lavaan: Structural Equation Model

The same model in SEM form, fitted with `lavaan`, should give nearly the
same estimates. In SEM, each variable at each occasion is a separate
observed variable in one row per individual (wide format). Each variable
has an intercept factor with loadings of 1, a slope factor with loadings
0, 1, 2, 3, and 4, and one residual factor per occasion with a loading
of 1.

#### Wide Data Set

[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) with
`long = FALSE` returns the data in wide format.

\
`data_wide`` ``<-`` `[`as.data.frame`](https://rdrr.io/r/base/as.data.frame.html)`(``sim``, long ``=`` ``FALSE``)`\
[`head`](https://rdrr.io/r/utils/head.html)`(``data_wide``)`\
`#>   id        y1_0           y2_0      y1_1       y2_1     y1_2       y2_2`\
`#> 1  1  2.37388906 -0.17266755503 3.2815034  0.5992761 3.168958  0.5420004`\
`#> 2  2 -0.01604581 -0.18109050141 0.6828646 -0.1135152 1.700621 -1.8224976`\
`#> 3  3  3.26382925  1.52047814091 5.8037340  2.7814303 6.188715  3.4654056`\
`#> 4  4  1.94339676 -0.13444204172 1.9723843 -0.1755396 1.899682  0.9515669`\
`#> 5  5  0.87525257 -2.33329417436 1.9247151 -0.3515431 2.077691 -0.2428386`\
`#> 6  6  0.04156401 -0.00005003437 0.5462923  1.5357655 1.735087  1.9415441`\
`#>       y1_3       y2_3     y1_4       y2_4`\
`#> 1 2.711132  0.5169754 3.487427  1.2647509`\
`#> 2 2.239767 -1.1882699 2.280529 -3.1482622`\
`#> 3 7.522857  4.3100330 7.272734  5.4493969`\
`#> 4 1.482315 -0.5940969 1.966155 -0.1135456`\
`#> 5 2.488611  0.2684330 2.861655  0.1558327`\
`#> 6 2.369504  3.4956264 2.910286  5.2712928`

#### Model

The model has the same structure for every occasion, so we write it with
[`paste0()`](https://rdrr.io/r/base/paste.html). The parameter labels
match the dynr names. Giving the residual effects and the process noise
the same label on every occasion constrains them to be equal over time,
as in the state space model.

\
`waves`` ``<-`` ``0``:``(``time`` ``-`` ``1``)`\
`now`` ``<-`` ``waves``[``-``1``]`\
`before`` ``<-`` ``waves``[``-``time``]`\
`model`` ``<-`` `[`paste`](https://rdrr.io/r/base/paste.html)`(`\
`  `[`c`](https://rdrr.io/r/base/c.html)`(`\
`    ``"# growth factors"``,`\
`    `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"i1 =~ "``, `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"1 * y1_"``, ``waves``, collapse ``=`` ``" + "``)``)``,`\
`    `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"i2 =~ "``, `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"1 * y2_"``, ``waves``, collapse ``=`` ``" + "``)``)``,`\
`    `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"s1 =~ "``, `[`paste0`](https://rdrr.io/r/base/paste.html)`(``waves``, ``" * y1_"``, ``waves``, collapse ``=`` ``" + "``)``)``,`\
`    `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"s2 =~ "``, `[`paste0`](https://rdrr.io/r/base/paste.html)`(``waves``, ``" * y2_"``, ``waves``, collapse ``=`` ``" + "``)``)``,`\
`    ``"# structured residuals"``,`\
`    `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"r1_"``, ``waves``, ``" =~ 1 * y1_"``, ``waves``)``,`\
`    `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"r2_"``, ``waves``, ``" =~ 1 * y2_"``, ``waves``)``,`\
`    ``"# autoregressive and cross-lagged effects of the residuals"``,`\
`    `[`paste0`](https://rdrr.io/r/base/paste.html)`(`\
`      ``"r1_"``, ``now``, ``" ~ beta_5_5 * r1_"``, ``before``, ``" + beta_5_6 * r2_"``, ``before`\
`    ``)``,`\
`    `[`paste0`](https://rdrr.io/r/base/paste.html)`(`\
`      ``"r2_"``, ``now``, ``" ~ beta_6_5 * r1_"``, ``before``, ``" + beta_6_6 * r2_"``, ``before`\
`    ``)``,`\
`    ``"# residuals at the first occasion"``,`\
`    ``"r1_0 ~~ sigma0_5_5 * r1_0"``,`\
`    ``"r2_0 ~~ sigma0_6_6 * r2_0"``,`\
`    ``"r1_0 ~~ sigma0_6_5 * r2_0"``,`\
`    ``"# process noise at later occasions"``,`\
`    `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"r1_"``, ``now``, ``" ~~ psi_5_5 * r1_"``, ``now``)``,`\
`    `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"r2_"``, ``now``, ``" ~~ psi_6_6 * r2_"``, ``now``)``,`\
`    `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"r1_"``, ``now``, ``" ~~ psi_6_5 * r2_"``, ``now``)``,`\
`    ``"# growth factors: means"``,`\
`    ``"i1 ~ mu0_1_1 * 1"``,`\
`    ``"i2 ~ mu0_2_1 * 1"``,`\
`    ``"s1 ~ mu0_3_1 * 1"``,`\
`    ``"s2 ~ mu0_4_1 * 1"``,`\
`    ``"# growth factors: variances and covariances"``,`\
`    ``"i1 ~~ sigma0_1_1 * i1"``,`\
`    ``"i2 ~~ sigma0_2_2 * i2"``,`\
`    ``"s1 ~~ sigma0_3_3 * s1"``,`\
`    ``"s2 ~~ sigma0_4_4 * s2"``,`\
`    ``"i1 ~~ sigma0_2_1 * i2"``,`\
`    ``"i1 ~~ sigma0_3_1 * s1"``,`\
`    ``"i1 ~~ sigma0_4_1 * s2"``,`\
`    ``"i2 ~~ sigma0_3_2 * s1"``,`\
`    ``"i2 ~~ sigma0_4_2 * s2"``,`\
`    ``"s1 ~~ sigma0_4_3 * s2"``,`\
`    ``"# growth factors are uncorrelated with the first residuals"``,`\
`    `[`paste0`](https://rdrr.io/r/base/paste.html)`(`[`c`](https://rdrr.io/r/base/c.html)`(``"i1"``, ``"i2"``, ``"s1"``, ``"s2"``)``, ``" ~~ 0 * r1_0 + 0 * r2_0"``)``,`\
`    ``"# no measurement error and no observed intercepts"``,`\
`    `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"y1_"``, ``waves``, ``" ~~ 0 * y1_"``, ``waves``)``,`\
`    `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"y2_"``, ``waves``, ``" ~~ 0 * y2_"``, ``waves``)``,`\
`    `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"y1_"``, ``waves``, ``" ~ 0 * 1"``)``,`\
`    `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"y2_"``, ``waves``, ``" ~ 0 * 1"``)`\
`  ``)``,`\
`  collapse ``=`` ``"\n"`\
`)`\
[`cat`](https://rdrr.io/r/base/cat.html)`(``model``)`\
`#> # growth factors`\
`#> i1 =~ 1 * y1_0 + 1 * y1_1 + 1 * y1_2 + 1 * y1_3 + 1 * y1_4`\
`#> i2 =~ 1 * y2_0 + 1 * y2_1 + 1 * y2_2 + 1 * y2_3 + 1 * y2_4`\
`#> s1 =~ 0 * y1_0 + 1 * y1_1 + 2 * y1_2 + 3 * y1_3 + 4 * y1_4`\
`#> s2 =~ 0 * y2_0 + 1 * y2_1 + 2 * y2_2 + 3 * y2_3 + 4 * y2_4`\
`#> # structured residuals`\
`#> r1_0 =~ 1 * y1_0`\
`#> r1_1 =~ 1 * y1_1`\
`#> r1_2 =~ 1 * y1_2`\
`#> r1_3 =~ 1 * y1_3`\
`#> r1_4 =~ 1 * y1_4`\
`#> r2_0 =~ 1 * y2_0`\
`#> r2_1 =~ 1 * y2_1`\
`#> r2_2 =~ 1 * y2_2`\
`#> r2_3 =~ 1 * y2_3`\
`#> r2_4 =~ 1 * y2_4`\
`#> # autoregressive and cross-lagged effects of the residuals`\
`#> r1_1 ~ beta_5_5 * r1_0 + beta_5_6 * r2_0`\
`#> r1_2 ~ beta_5_5 * r1_1 + beta_5_6 * r2_1`\
`#> r1_3 ~ beta_5_5 * r1_2 + beta_5_6 * r2_2`\
`#> r1_4 ~ beta_5_5 * r1_3 + beta_5_6 * r2_3`\
`#> r2_1 ~ beta_6_5 * r1_0 + beta_6_6 * r2_0`\
`#> r2_2 ~ beta_6_5 * r1_1 + beta_6_6 * r2_1`\
`#> r2_3 ~ beta_6_5 * r1_2 + beta_6_6 * r2_2`\
`#> r2_4 ~ beta_6_5 * r1_3 + beta_6_6 * r2_3`\
`#> # residuals at the first occasion`\
`#> r1_0 ~~ sigma0_5_5 * r1_0`\
`#> r2_0 ~~ sigma0_6_6 * r2_0`\
`#> r1_0 ~~ sigma0_6_5 * r2_0`\
`#> # process noise at later occasions`\
`#> r1_1 ~~ psi_5_5 * r1_1`\
`#> r1_2 ~~ psi_5_5 * r1_2`\
`#> r1_3 ~~ psi_5_5 * r1_3`\
`#> r1_4 ~~ psi_5_5 * r1_4`\
`#> r2_1 ~~ psi_6_6 * r2_1`\
`#> r2_2 ~~ psi_6_6 * r2_2`\
`#> r2_3 ~~ psi_6_6 * r2_3`\
`#> r2_4 ~~ psi_6_6 * r2_4`\
`#> r1_1 ~~ psi_6_5 * r2_1`\
`#> r1_2 ~~ psi_6_5 * r2_2`\
`#> r1_3 ~~ psi_6_5 * r2_3`\
`#> r1_4 ~~ psi_6_5 * r2_4`\
`#> # growth factors: means`\
`#> i1 ~ mu0_1_1 * 1`\
`#> i2 ~ mu0_2_1 * 1`\
`#> s1 ~ mu0_3_1 * 1`\
`#> s2 ~ mu0_4_1 * 1`\
`#> # growth factors: variances and covariances`\
`#> i1 ~~ sigma0_1_1 * i1`\
`#> i2 ~~ sigma0_2_2 * i2`\
`#> s1 ~~ sigma0_3_3 * s1`\
`#> s2 ~~ sigma0_4_4 * s2`\
`#> i1 ~~ sigma0_2_1 * i2`\
`#> i1 ~~ sigma0_3_1 * s1`\
`#> i1 ~~ sigma0_4_1 * s2`\
`#> i2 ~~ sigma0_3_2 * s1`\
`#> i2 ~~ sigma0_4_2 * s2`\
`#> s1 ~~ sigma0_4_3 * s2`\
`#> # growth factors are uncorrelated with the first residuals`\
`#> i1 ~~ 0 * r1_0 + 0 * r2_0`\
`#> i2 ~~ 0 * r1_0 + 0 * r2_0`\
`#> s1 ~~ 0 * r1_0 + 0 * r2_0`\
`#> s2 ~~ 0 * r1_0 + 0 * r2_0`\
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
`#>   Number of model parameters                        45`\
`#>   Number of equality constraints                    21`\
`#> `\
`#>   Number of observations                           500`\
`#> `\
`#> Model Test User Model:`\
`#>                                                       `\
`#>   Test statistic                                37.871`\
`#>   Degrees of freedom                                41`\
`#>   P-value (Chi-square)                           0.610`\
`#>                                                       `\
`#>   Browne's residual (NT model-based) test             `\
`#>   Test statistic                                37.597`\
`#>   Degrees of freedom                                41`\
`#>   P-value (Chi-square)                           0.623`\
`#> `\
`#> Parameter Estimates:`\
`#> `\
`#>   Standard errors                             Standard`\
`#>   Information                                 Expected`\
`#>   Information saturated (h1) model          Structured`\
`#> `\
`#> Latent Variables:`\
`#>                    Estimate  Std.Err  z-value  P(>|z|)`\
`#>   i1 =~                                               `\
`#>     y1_0              1.000                           `\
`#>     y1_1              1.000                           `\
`#>     y1_2              1.000                           `\
`#>     y1_3              1.000                           `\
`#>     y1_4              1.000                           `\
`#>   i2 =~                                               `\
`#>     y2_0              1.000                           `\
`#>     y2_1              1.000                           `\
`#>     y2_2              1.000                           `\
`#>     y2_3              1.000                           `\
`#>     y2_4              1.000                           `\
`#>   s1 =~                                               `\
`#>     y1_0              0.000                           `\
`#>     y1_1              1.000                           `\
`#>     y1_2              2.000                           `\
`#>     y1_3              3.000                           `\
`#>     y1_4              4.000                           `\
`#>   s2 =~                                               `\
`#>     y2_0              0.000                           `\
`#>     y2_1              1.000                           `\
`#>     y2_2              2.000                           `\
`#>     y2_3              3.000                           `\
`#>     y2_4              4.000                           `\
`#>   r1_0 =~                                             `\
`#>     y1_0              1.000                           `\
`#>   r1_1 =~                                             `\
`#>     y1_1              1.000                           `\
`#>   r1_2 =~                                             `\
`#>     y1_2              1.000                           `\
`#>   r1_3 =~                                             `\
`#>     y1_3              1.000                           `\
`#>   r1_4 =~                                             `\
`#>     y1_4              1.000                           `\
`#>   r2_0 =~                                             `\
`#>     y2_0              1.000                           `\
`#>   r2_1 =~                                             `\
`#>     y2_1              1.000                           `\
`#>   r2_2 =~                                             `\
`#>     y2_2              1.000                           `\
`#>   r2_3 =~                                             `\
`#>     y2_3              1.000                           `\
`#>   r2_4 =~                                             `\
`#>     y2_4              1.000                           `\
`#> `\
`#> Regressions:`\
`#>                    Estimate  Std.Err  z-value  P(>|z|)`\
`#>   r1_1 ~                                              `\
`#>     r1_0   (b_5_5)    0.433    0.068    6.329    0.000`\
`#>     r2_0   (b_5_6)    0.099    0.048    2.054    0.040`\
`#>   r1_2 ~                                              `\
`#>     r1_1   (b_5_5)    0.433    0.068    6.329    0.000`\
`#>     r2_1   (b_5_6)    0.099    0.048    2.054    0.040`\
`#>   r1_3 ~                                              `\
`#>     r1_2   (b_5_5)    0.433    0.068    6.329    0.000`\
`#>     r2_2   (b_5_6)    0.099    0.048    2.054    0.040`\
`#>   r1_4 ~                                              `\
`#>     r1_3   (b_5_5)    0.433    0.068    6.329    0.000`\
`#>     r2_3   (b_5_6)    0.099    0.048    2.054    0.040`\
`#>   r2_1 ~                                              `\
`#>     r1_0   (b_6_5)    0.156    0.054    2.888    0.004`\
`#>     r2_0   (b_6_6)    0.339    0.064    5.329    0.000`\
`#>   r2_2 ~                                              `\
`#>     r1_1   (b_6_5)    0.156    0.054    2.888    0.004`\
`#>     r2_1   (b_6_6)    0.339    0.064    5.329    0.000`\
`#>   r2_3 ~                                              `\
`#>     r1_2   (b_6_5)    0.156    0.054    2.888    0.004`\
`#>     r2_2   (b_6_6)    0.339    0.064    5.329    0.000`\
`#>   r2_4 ~                                              `\
`#>     r1_3   (b_6_5)    0.156    0.054    2.888    0.004`\
`#>     r2_3   (b_6_6)    0.339    0.064    5.329    0.000`\
`#> `\
`#> Covariances:`\
`#>                    Estimate  Std.Err  z-value  P(>|z|)`\
`#>   r1_0 ~~                                             `\
`#>     r2_0    (s0_6)    0.225    0.110    2.047    0.041`\
`#>  .r1_1 ~~                                             `\
`#>    .r2_1    (p_6_)    0.094    0.020    4.719    0.000`\
`#>  .r1_2 ~~                                             `\
`#>    .r2_2    (p_6_)    0.094    0.020    4.719    0.000`\
`#>  .r1_3 ~~                                             `\
`#>    .r2_3    (p_6_)    0.094    0.020    4.719    0.000`\
`#>  .r1_4 ~~                                             `\
`#>    .r2_4    (p_6_)    0.094    0.020    4.719    0.000`\
`#>   i1 ~~                                               `\
`#>     i2      (s0_2)    0.327    0.121    2.705    0.007`\
`#>     s1    (s0_3_1)    0.080    0.033    2.413    0.016`\
`#>     s2    (s0_4_1)    0.025    0.029    0.838    0.402`\
`#>   i2 ~~                                               `\
`#>     s1    (s0_3_2)    0.039    0.029    1.338    0.181`\
`#>     s2    (s0_4_2)    0.098    0.032    3.042    0.002`\
`#>   s1 ~~                                               `\
`#>     s2    (s0_4_3)    0.019    0.010    1.883    0.060`\
`#>   i1 ~~                                               `\
`#>     r1_0              0.000                           `\
`#>     r2_0              0.000                           `\
`#>   i2 ~~                                               `\
`#>     r1_0              0.000                           `\
`#>     r2_0              0.000                           `\
`#>   s1 ~~                                               `\
`#>     r1_0              0.000                           `\
`#>     r2_0              0.000                           `\
`#>   s2 ~~                                               `\
`#>     r1_0              0.000                           `\
`#>     r2_0              0.000                           `\
`#> `\
`#> Intercepts:`\
`#>                    Estimate  Std.Err  z-value  P(>|z|)`\
`#>     i1      (m0_1)    1.877    0.051   36.636    0.000`\
`#>     i2      (m0_2)    0.900    0.052   17.480    0.000`\
`#>     s1      (m0_3)    0.494    0.017   28.626    0.000`\
`#>     s2      (m0_4)    0.316    0.017   18.179    0.000`\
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
`#>     r1_0    (s0_5)    0.505    0.135    3.735    0.000`\
`#>     r2_0    (s0_6)    0.581    0.127    4.573    0.000`\
`#>    .r1_1    (p_5_)    0.399    0.027   14.928    0.000`\
`#>    .r1_2    (p_5_)    0.399    0.027   14.928    0.000`\
`#>    .r1_3    (p_5_)    0.399    0.027   14.928    0.000`\
`#>    .r1_4    (p_5_)    0.399    0.027   14.928    0.000`\
`#>    .r2_1    (p_6_)    0.405    0.026   15.310    0.000`\
`#>    .r2_2    (p_6_)    0.405    0.026   15.310    0.000`\
`#>    .r2_3    (p_6_)    0.405    0.026   15.310    0.000`\
`#>    .r2_4    (p_6_)    0.405    0.026   15.310    0.000`\
`#>     i1      (s0_1)    0.868    0.151    5.757    0.000`\
`#>     i2      (s0_2)    0.853    0.143    5.980    0.000`\
`#>     s1      (s0_3)    0.090    0.013    6.714    0.000`\
`#>     s2      (s0_4)    0.090    0.013    6.812    0.000`\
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
population values. The variances and covariances of the growth factors
are one block of `S`: the first four rows and columns of the label
matrix and of \boldsymbol{\Sigma}\_{0}.

\
`waves`` ``<-`` ``0``:``(``time`` ``-`` ``1``)`\
`y1`` ``<-`` `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"y1_"``, ``waves``)`\
`y2`` ``<-`` `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"y2_"``, ``waves``)`\
`r1`` ``<-`` `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"r1_"``, ``waves``)`\
`r2`` ``<-`` `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"r2_"``, ``waves``)`\
`growth`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"i1"``, ``"i2"``, ``"s1"``, ``"s2"``)`\
`manifest`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``y1``, ``y2``)`\
`latent`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``growth``, ``r1``, ``r2``)`\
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
`# growth factors`\
`a_values``[``y1``, ``"i1"``]`` ``<-`` ``1`\
`a_values``[``y2``, ``"i2"``]`` ``<-`` ``1`\
`a_values``[``y1``, ``"s1"``]`` ``<-`` ``waves`\
`a_values``[``y2``, ``"s2"``]`` ``<-`` ``waves`\
`# structured residuals`\
`a_values``[`[`cbind`](https://rdrr.io/r/base/cbind.html)`(``y1``, ``r1``)``]`` ``<-`` ``1`\
`a_values``[`[`cbind`](https://rdrr.io/r/base/cbind.html)`(``y2``, ``r2``)``]`` ``<-`` ``1`\
`# autoregressive and cross-lagged effects of the residuals`\
`a_labels``[`[`cbind`](https://rdrr.io/r/base/cbind.html)`(``r1``[``-``1``]``, ``r1``[``-``time``]``)``]`` ``<-`` ``"beta_5_5"`\
`a_values``[`[`cbind`](https://rdrr.io/r/base/cbind.html)`(``r1``[``-``1``]``, ``r1``[``-``time``]``)``]`` ``<-`` ``beta``[``5``, ``5``]`\
`a_labels``[`[`cbind`](https://rdrr.io/r/base/cbind.html)`(``r1``[``-``1``]``, ``r2``[``-``time``]``)``]`` ``<-`` ``"beta_5_6"`\
`a_values``[`[`cbind`](https://rdrr.io/r/base/cbind.html)`(``r1``[``-``1``]``, ``r2``[``-``time``]``)``]`` ``<-`` ``beta``[``5``, ``6``]`\
`a_labels``[`[`cbind`](https://rdrr.io/r/base/cbind.html)`(``r2``[``-``1``]``, ``r1``[``-``time``]``)``]`` ``<-`` ``"beta_6_5"`\
`a_values``[`[`cbind`](https://rdrr.io/r/base/cbind.html)`(``r2``[``-``1``]``, ``r1``[``-``time``]``)``]`` ``<-`` ``beta``[``6``, ``5``]`\
`a_labels``[`[`cbind`](https://rdrr.io/r/base/cbind.html)`(``r2``[``-``1``]``, ``r2``[``-``time``]``)``]`` ``<-`` ``"beta_6_6"`\
`a_values``[`[`cbind`](https://rdrr.io/r/base/cbind.html)`(``r2``[``-``1``]``, ``r2``[``-``time``]``)``]`` ``<-`` ``beta``[``6``, ``6``]`\
`# residuals at the first occasion`\
`first`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"r1_0"``, ``"r2_0"``)`\
`s_labels``[``first``, ``first``]`` ``<-`` ``params_sigma0``[``5``:``6``, ``5``:``6``]`\
`s_values``[``first``, ``first``]`` ``<-`` ``sigma0``[``5``:``6``, ``5``:``6``]`\
`# process noise at later occasions`\
`s_labels``[`[`cbind`](https://rdrr.io/r/base/cbind.html)`(``r1``[``-``1``]``, ``r1``[``-``1``]``)``]`` ``<-`` ``"psi_5_5"`\
`s_values``[`[`cbind`](https://rdrr.io/r/base/cbind.html)`(``r1``[``-``1``]``, ``r1``[``-``1``]``)``]`` ``<-`` ``psi``[``5``, ``5``]`\
`s_labels``[`[`cbind`](https://rdrr.io/r/base/cbind.html)`(``r2``[``-``1``]``, ``r2``[``-``1``]``)``]`` ``<-`` ``"psi_6_6"`\
`s_values``[`[`cbind`](https://rdrr.io/r/base/cbind.html)`(``r2``[``-``1``]``, ``r2``[``-``1``]``)``]`` ``<-`` ``psi``[``6``, ``6``]`\
`s_labels``[`[`cbind`](https://rdrr.io/r/base/cbind.html)`(``r2``[``-``1``]``, ``r1``[``-``1``]``)``]`` ``<-`` ``"psi_6_5"`\
`s_values``[`[`cbind`](https://rdrr.io/r/base/cbind.html)`(``r2``[``-``1``]``, ``r1``[``-``1``]``)``]`` ``<-`` ``psi``[``6``, ``5``]`\
`s_labels``[`[`cbind`](https://rdrr.io/r/base/cbind.html)`(``r1``[``-``1``]``, ``r2``[``-``1``]``)``]`` ``<-`` ``"psi_6_5"`\
`s_values``[`[`cbind`](https://rdrr.io/r/base/cbind.html)`(``r1``[``-``1``]``, ``r2``[``-``1``]``)``]`` ``<-`` ``psi``[``6``, ``5``]`\
`# growth factors: means`\
`m_labels``[``1``, ``growth``]`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"mu0_1_1"``, ``"mu0_2_1"``, ``"mu0_3_1"``, ``"mu0_4_1"``)`\
`m_values``[``1``, ``growth``]`` ``<-`` ``mu0``[``1``:``4``]`\
`# growth factors: variances and covariances`\
`s_labels``[``growth``, ``growth``]`` ``<-`` ``params_sigma0``[``1``:``4``, ``1``:``4``]`\
`s_values``[``growth``, ``growth``]`` ``<-`` ``sigma0``[``1``:``4``, ``1``:``4``]`\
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
`  name ``=`` ``"lcm_sr_sem"``,`\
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
`#> Summary of lcm_sr_sem `\
`#>  `\
`#> free parameters:`\
`#>          name matrix  row  col   Estimate   Std.Error A`\
`#> 1    beta_5_5      A r1_1 r1_0 0.43325215 0.066555249  `\
`#> 2    beta_6_5      A r2_1 r1_0 0.15647526 0.052288930  `\
`#> 3    beta_5_6      A r1_1 r2_0 0.09942454 0.046879281  `\
`#> 4    beta_6_6      A r2_1 r2_0 0.33925792 0.061479895  `\
`#> 5  sigma0_1_1      S   i1   i1 0.86756236 0.146880297  `\
`#> 6  sigma0_2_1      S   i1   i2 0.32712419 0.117756103  `\
`#> 7  sigma0_2_2      S   i2   i2 0.85296209 0.139498406  `\
`#> 8  sigma0_3_1      S   i1   s1 0.07984164 0.031990243  `\
`#> 9  sigma0_3_2      S   i2   s1 0.03881460 0.028422367  `\
`#> 10 sigma0_3_3      S   s1   s1 0.09039945 0.013016348  `\
`#> 11 sigma0_4_1      S   i1   s2 0.02457567 0.028593936  `\
`#> 12 sigma0_4_2      S   i2   s2 0.09792767 0.031541239  `\
`#> 13 sigma0_4_3      S   s1   s2 0.01933410 0.009873905  `\
`#> 14 sigma0_4_4      S   s2   s2 0.09031000 0.012818435  `\
`#> 15 sigma0_5_5      S r1_0 r1_0 0.50518998 0.130238742  `\
`#> 16    psi_5_5      S r1_1 r1_1 0.39873653 0.026040408  `\
`#> 17 sigma0_6_5      S r1_0 r2_0 0.22539095 0.106395074  `\
`#> 18 sigma0_6_6      S r2_0 r2_0 0.58143739 0.123363207  `\
`#> 19    psi_6_5      S r1_1 r2_1 0.09416597 0.019201006  `\
`#> 20    psi_6_6      S r2_1 r2_1 0.40523007 0.025639587  `\
`#> 21    mu0_1_1      M    1   i1 1.87733281 0.051431517  `\
`#> 22    mu0_2_1      M    1   i2 0.90025001 0.051618598  `\
`#> 23    mu0_3_1      M    1   s1 0.49395109 0.017289826  `\
`#> 24    mu0_4_1      M    1   s2 0.31639531 0.017431179  `\
`#> `\
`#> Model Statistics: `\
`#>                |  Parameters  |  Degrees of Freedom  |  Fit (-2lnL units)`\
`#>        Model:             24                   4976              12609.24`\
`#>    Saturated:             65                   4935                    NA`\
`#> Independence:             20                   4980                    NA`\
`#> Number of observations/statistics: 500/5000`\
`#> `\
`#> Information Criteria: `\
`#>       |  df Penalty  |  Parameters Penalty  |  Sample-Size Adjusted`\
`#> AIC:       2657.237               12657.24                 12659.76`\
`#> BIC:     -18314.653               12758.39                 12682.21`\
`#> To get additional fit indices, see help(mxRefModels)`\
`#> timestamp: 2026-12-14 19:50:39 `\
`#> Wall clock time: 0.06543684 secs `\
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
`population`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(`\
`  mu0_1_1 ``=`` ``mu0``[``1``]``,`\
`  mu0_2_1 ``=`` ``mu0``[``2``]``,`\
`  mu0_3_1 ``=`` ``mu0``[``3``]``,`\
`  mu0_4_1 ``=`` ``mu0``[``4``]``,`\
`  sigma0_1_1 ``=`` ``sigma0``[``1``, ``1``]``,`\
`  sigma0_2_1 ``=`` ``sigma0``[``2``, ``1``]``,`\
`  sigma0_3_1 ``=`` ``sigma0``[``3``, ``1``]``,`\
`  sigma0_4_1 ``=`` ``sigma0``[``4``, ``1``]``,`\
`  sigma0_2_2 ``=`` ``sigma0``[``2``, ``2``]``,`\
`  sigma0_3_2 ``=`` ``sigma0``[``3``, ``2``]``,`\
`  sigma0_4_2 ``=`` ``sigma0``[``4``, ``2``]``,`\
`  sigma0_3_3 ``=`` ``sigma0``[``3``, ``3``]``,`\
`  sigma0_4_3 ``=`` ``sigma0``[``4``, ``3``]``,`\
`  sigma0_4_4 ``=`` ``sigma0``[``4``, ``4``]``,`\
`  sigma0_5_5 ``=`` ``sigma0``[``5``, ``5``]``,`\
`  sigma0_6_5 ``=`` ``sigma0``[``6``, ``5``]``,`\
`  sigma0_6_6 ``=`` ``sigma0``[``6``, ``6``]``,`\
`  beta_5_5 ``=`` ``beta``[``5``, ``5``]``,`\
`  beta_5_6 ``=`` ``beta``[``5``, ``6``]``,`\
`  beta_6_5 ``=`` ``beta``[``6``, ``5``]``,`\
`  beta_6_6 ``=`` ``beta``[``6``, ``6``]``,`\
`  psi_5_5 ``=`` ``psi``[``5``, ``5``]``,`\
`  psi_6_5 ``=`` ``psi``[``6``, ``5``]``,`\
`  psi_6_6 ``=`` ``psi``[``6``, ``6``]`\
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

| Parameter  | Population | Estimate |    SE |   Bias |   2.5% | 97.5% | Covers |
|:-----------|-----------:|---------:|------:|-------:|-------:|------:|:-------|
| mu0_1_1    |      2.000 |    1.877 | 0.051 | -0.123 |  1.776 | 1.978 | FALSE  |
| mu0_2_1    |      1.000 |    0.900 | 0.052 | -0.100 |  0.799 | 1.001 | TRUE   |
| mu0_3_1    |      0.500 |    0.494 | 0.017 | -0.006 |  0.460 | 0.528 | TRUE   |
| mu0_4_1    |      0.300 |    0.316 | 0.017 |  0.016 |  0.282 | 0.350 | TRUE   |
| sigma0_1_1 |      1.000 |    0.870 | 0.148 | -0.130 |  0.580 | 1.159 | TRUE   |
| sigma0_2_1 |      0.400 |    0.329 | 0.118 | -0.071 |  0.098 | 0.561 | TRUE   |
| sigma0_3_1 |      0.100 |    0.079 | 0.032 | -0.021 |  0.016 | 0.142 | TRUE   |
| sigma0_4_1 |      0.050 |    0.024 | 0.029 | -0.026 | -0.032 | 0.080 | TRUE   |
| sigma0_2_2 |      1.000 |    0.855 | 0.140 | -0.145 |  0.581 | 1.129 | TRUE   |
| sigma0_3_2 |      0.050 |    0.038 | 0.029 | -0.012 | -0.018 | 0.094 | TRUE   |
| sigma0_4_2 |      0.100 |    0.097 | 0.032 | -0.003 |  0.036 | 0.159 | TRUE   |
| sigma0_3_3 |      0.100 |    0.091 | 0.013 | -0.009 |  0.065 | 0.116 | TRUE   |
| sigma0_4_3 |      0.030 |    0.019 | 0.010 | -0.011 |  0.000 | 0.039 | TRUE   |
| sigma0_4_4 |      0.100 |    0.090 | 0.013 | -0.010 |  0.065 | 0.116 | TRUE   |
| sigma0_5_5 |      0.498 |    0.503 | 0.131 |  0.006 |  0.247 | 0.760 | TRUE   |
| sigma0_6_5 |      0.166 |    0.223 | 0.107 |  0.057 |  0.014 | 0.432 | TRUE   |
| sigma0_6_6 |      0.468 |    0.579 | 0.123 |  0.111 |  0.338 | 0.821 | TRUE   |
| beta_5_5   |      0.400 |    0.433 | 0.067 |  0.033 |  0.302 | 0.563 | TRUE   |
| beta_5_6   |      0.100 |    0.099 | 0.047 | -0.001 |  0.007 | 0.191 | TRUE   |
| beta_6_5   |      0.150 |    0.156 | 0.052 |  0.006 |  0.053 | 0.258 | TRUE   |
| beta_6_6   |      0.300 |    0.338 | 0.062 |  0.038 |  0.218 | 0.459 | TRUE   |
| psi_5_5    |      0.400 |    0.398 | 0.026 | -0.002 |  0.347 | 0.450 | TRUE   |
| psi_6_5    |      0.100 |    0.094 | 0.019 | -0.006 |  0.056 | 0.131 | TRUE   |
| psi_6_6    |      0.400 |    0.405 | 0.026 |  0.005 |  0.355 | 0.455 | TRUE   |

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

| Parameter  | Population | Estimate |    SE |   Bias |   2.5% | 97.5% | Covers |
|:-----------|-----------:|---------:|------:|-------:|-------:|------:|:-------|
| mu0_1_1    |      2.000 |    1.877 | 0.051 | -0.123 |  1.777 | 1.978 | FALSE  |
| mu0_2_1    |      1.000 |    0.900 | 0.052 | -0.100 |  0.799 | 1.001 | TRUE   |
| mu0_3_1    |      0.500 |    0.494 | 0.017 | -0.006 |  0.460 | 0.528 | TRUE   |
| mu0_4_1    |      0.300 |    0.316 | 0.017 |  0.016 |  0.282 | 0.351 | TRUE   |
| sigma0_1_1 |      1.000 |    0.868 | 0.147 | -0.132 |  0.580 | 1.155 | TRUE   |
| sigma0_2_1 |      0.400 |    0.327 | 0.118 | -0.073 |  0.097 | 0.558 | TRUE   |
| sigma0_3_1 |      0.100 |    0.080 | 0.032 | -0.020 |  0.017 | 0.142 | TRUE   |
| sigma0_4_1 |      0.050 |    0.025 | 0.029 | -0.025 | -0.031 | 0.081 | TRUE   |
| sigma0_2_2 |      1.000 |    0.853 | 0.139 | -0.147 |  0.580 | 1.126 | TRUE   |
| sigma0_3_2 |      0.050 |    0.039 | 0.028 | -0.011 | -0.017 | 0.094 | TRUE   |
| sigma0_4_2 |      0.100 |    0.098 | 0.032 | -0.002 |  0.036 | 0.160 | TRUE   |
| sigma0_3_3 |      0.100 |    0.090 | 0.013 | -0.010 |  0.065 | 0.116 | TRUE   |
| sigma0_4_3 |      0.030 |    0.019 | 0.010 | -0.011 |  0.000 | 0.039 | TRUE   |
| sigma0_4_4 |      0.100 |    0.090 | 0.013 | -0.010 |  0.065 | 0.115 | TRUE   |
| sigma0_5_5 |      0.498 |    0.505 | 0.130 |  0.008 |  0.250 | 0.760 | TRUE   |
| sigma0_6_5 |      0.166 |    0.225 | 0.106 |  0.059 |  0.017 | 0.434 | TRUE   |
| sigma0_6_6 |      0.468 |    0.581 | 0.123 |  0.113 |  0.340 | 0.823 | TRUE   |
| beta_5_5   |      0.400 |    0.433 | 0.067 |  0.033 |  0.303 | 0.564 | TRUE   |
| beta_5_6   |      0.100 |    0.099 | 0.047 | -0.001 |  0.008 | 0.191 | TRUE   |
| beta_6_5   |      0.150 |    0.156 | 0.052 |  0.006 |  0.054 | 0.259 | TRUE   |
| beta_6_6   |      0.300 |    0.339 | 0.061 |  0.039 |  0.219 | 0.460 | TRUE   |
| psi_5_5    |      0.400 |    0.399 | 0.026 | -0.001 |  0.348 | 0.450 | TRUE   |
| psi_6_5    |      0.100 |    0.094 | 0.019 | -0.006 |  0.057 | 0.132 | TRUE   |
| psi_6_6    |      0.400 |    0.405 | 0.026 |  0.005 |  0.355 | 0.455 | TRUE   |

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

| Parameter  | Population | Estimate |    SE |   Bias |   2.5% | 97.5% | Covers |
|:-----------|-----------:|---------:|------:|-------:|-------:|------:|:-------|
| mu0_1_1    |      2.000 |    1.877 | 0.051 | -0.123 |  1.777 | 1.978 | FALSE  |
| mu0_2_1    |      1.000 |    0.900 | 0.052 | -0.100 |  0.799 | 1.001 | TRUE   |
| mu0_3_1    |      0.500 |    0.494 | 0.017 | -0.006 |  0.460 | 0.528 | TRUE   |
| mu0_4_1    |      0.300 |    0.316 | 0.017 |  0.016 |  0.282 | 0.351 | TRUE   |
| sigma0_1_1 |      1.000 |    0.868 | 0.151 | -0.132 |  0.572 | 1.163 | TRUE   |
| sigma0_2_1 |      0.400 |    0.327 | 0.121 | -0.073 |  0.090 | 0.564 | TRUE   |
| sigma0_3_1 |      0.100 |    0.080 | 0.033 | -0.020 |  0.015 | 0.145 | TRUE   |
| sigma0_4_1 |      0.050 |    0.025 | 0.029 | -0.025 | -0.033 | 0.082 | TRUE   |
| sigma0_2_2 |      1.000 |    0.853 | 0.143 | -0.147 |  0.573 | 1.133 | TRUE   |
| sigma0_3_2 |      0.050 |    0.039 | 0.029 | -0.011 | -0.018 | 0.096 | TRUE   |
| sigma0_4_2 |      0.100 |    0.098 | 0.032 | -0.002 |  0.035 | 0.161 | TRUE   |
| sigma0_3_3 |      0.100 |    0.090 | 0.013 | -0.010 |  0.064 | 0.117 | TRUE   |
| sigma0_4_3 |      0.030 |    0.019 | 0.010 | -0.011 | -0.001 | 0.039 | TRUE   |
| sigma0_4_4 |      0.100 |    0.090 | 0.013 | -0.010 |  0.064 | 0.116 | TRUE   |
| sigma0_5_5 |      0.498 |    0.505 | 0.135 |  0.008 |  0.240 | 0.770 | TRUE   |
| sigma0_6_5 |      0.166 |    0.225 | 0.110 |  0.059 |  0.010 | 0.441 | TRUE   |
| sigma0_6_6 |      0.468 |    0.581 | 0.127 |  0.113 |  0.332 | 0.831 | TRUE   |
| beta_5_5   |      0.400 |    0.433 | 0.068 |  0.033 |  0.299 | 0.567 | TRUE   |
| beta_5_6   |      0.100 |    0.099 | 0.048 | -0.001 |  0.005 | 0.194 | TRUE   |
| beta_6_5   |      0.150 |    0.156 | 0.054 |  0.006 |  0.050 | 0.263 | TRUE   |
| beta_6_6   |      0.300 |    0.339 | 0.064 |  0.039 |  0.214 | 0.464 | TRUE   |
| psi_5_5    |      0.400 |    0.399 | 0.027 | -0.001 |  0.346 | 0.451 | TRUE   |
| psi_6_5    |      0.100 |    0.094 | 0.020 | -0.006 |  0.055 | 0.133 | TRUE   |
| psi_6_6    |      0.400 |    0.405 | 0.026 |  0.005 |  0.353 | 0.457 | TRUE   |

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

| Parameter  | Population | Estimate |    SE |   Bias |   2.5% | 97.5% | Covers |
|:-----------|-----------:|---------:|------:|-------:|-------:|------:|:-------|
| mu0_1_1    |      2.000 |    1.877 | 0.051 | -0.123 |  1.777 | 1.978 | FALSE  |
| mu0_2_1    |      1.000 |    0.900 | 0.052 | -0.100 |  0.799 | 1.001 | TRUE   |
| mu0_3_1    |      0.500 |    0.494 | 0.017 | -0.006 |  0.460 | 0.528 | TRUE   |
| mu0_4_1    |      0.300 |    0.316 | 0.017 |  0.016 |  0.282 | 0.351 | TRUE   |
| sigma0_1_1 |      1.000 |    0.868 | 0.147 | -0.132 |  0.580 | 1.155 | TRUE   |
| sigma0_2_1 |      0.400 |    0.327 | 0.118 | -0.073 |  0.096 | 0.558 | TRUE   |
| sigma0_3_1 |      0.100 |    0.080 | 0.032 | -0.020 |  0.017 | 0.143 | TRUE   |
| sigma0_4_1 |      0.050 |    0.025 | 0.029 | -0.025 | -0.031 | 0.081 | TRUE   |
| sigma0_2_2 |      1.000 |    0.853 | 0.139 | -0.147 |  0.580 | 1.126 | TRUE   |
| sigma0_3_2 |      0.050 |    0.039 | 0.028 | -0.011 | -0.017 | 0.095 | TRUE   |
| sigma0_4_2 |      0.100 |    0.098 | 0.032 | -0.002 |  0.036 | 0.160 | TRUE   |
| sigma0_3_3 |      0.100 |    0.090 | 0.013 | -0.010 |  0.065 | 0.116 | TRUE   |
| sigma0_4_3 |      0.030 |    0.019 | 0.010 | -0.011 |  0.000 | 0.039 | TRUE   |
| sigma0_4_4 |      0.100 |    0.090 | 0.013 | -0.010 |  0.065 | 0.115 | TRUE   |
| sigma0_5_5 |      0.498 |    0.505 | 0.130 |  0.008 |  0.250 | 0.760 | TRUE   |
| sigma0_6_5 |      0.166 |    0.225 | 0.106 |  0.059 |  0.017 | 0.434 | TRUE   |
| sigma0_6_6 |      0.468 |    0.581 | 0.123 |  0.113 |  0.340 | 0.823 | TRUE   |
| beta_5_5   |      0.400 |    0.433 | 0.067 |  0.033 |  0.303 | 0.564 | TRUE   |
| beta_5_6   |      0.100 |    0.099 | 0.047 | -0.001 |  0.008 | 0.191 | TRUE   |
| beta_6_5   |      0.150 |    0.156 | 0.052 |  0.006 |  0.054 | 0.259 | TRUE   |
| beta_6_6   |      0.300 |    0.339 | 0.061 |  0.039 |  0.219 | 0.460 | TRUE   |
| psi_5_5    |      0.400 |    0.399 | 0.026 | -0.001 |  0.348 | 0.450 | TRUE   |
| psi_6_5    |      0.100 |    0.094 | 0.019 | -0.006 |  0.057 | 0.132 | TRUE   |
| psi_6_6    |      0.400 |    0.405 | 0.026 |  0.005 |  0.355 | 0.455 | TRUE   |

Population values and OpenMx SEM estimates (one simulated data set)
{.table}

### All Methods

The estimates of every method side by side. The methods maximize the
same likelihood, so their estimates should agree closely. From the
starting values above, the `dynr` optimizer stops slightly before the
optimum: its estimates of the initial covariance matrix
\boldsymbol{\Sigma}\_{0} differ from those of the other methods in the
third decimal, and its -2 log-likelihood is about 0.002 higher. Started
from the `OpenMx` estimates, `dynr` stays at the optimum and agrees with
the other methods. The table uses this refit, so its `dynr` column is
not an independent fit.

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
`#> Original fitted parameters:  0.4332514 0.09942311 0.1564739 0.3392568 `\
`#> -0.9194555 0.2361594 -0.9597428 1.877332 0.9002496 0.4939513 0.3163953 `\
`#> -0.1420677 0.3770613 0.09202923 0.02832652 -0.3152365 0.011936 0.1215166 `\
`#> -2.489545 0.1930625 -2.58034 -0.6828211 0.4461503 -0.7321398 `\
`#> `\
`#> Transformed fitted parameters:  0.4332514 0.09942311 0.1564739 0.3392568 `\
`#> 0.3987361 0.0941653 0.4052294 1.877332 0.9002496 0.4939513 0.3163953 0.8675626 `\
`#> 0.3271243 0.07984111 0.02457503 0.8529622 0.03881369 0.09792676 0.09039935 `\
`#> 0.01933396 0.09030982 0.5051898 0.2253906 0.581437 `\
`#> `\
`#> Doing end processing`\
`#> Successful trial`\
`#> Total Time: 12.50272 `\
`#> Backend Time: 12.08739`\
`dynr_est`` ``<-`` `[`coef`](https://rdrr.io/r/stats/coef.html)`(``dynr_refit``)`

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
| mu0_1_1    |      2.000 | 1.877 |        1.877 |  1.877 |        1.877 |
| mu0_2_1    |      1.000 | 0.900 |        0.900 |  0.900 |        0.900 |
| mu0_3_1    |      0.500 | 0.494 |        0.494 |  0.494 |        0.494 |
| mu0_4_1    |      0.300 | 0.316 |        0.316 |  0.316 |        0.316 |
| sigma0_1_1 |      1.000 | 0.868 |        0.868 |  0.868 |        0.868 |
| sigma0_2_1 |      0.400 | 0.327 |        0.327 |  0.327 |        0.327 |
| sigma0_3_1 |      0.100 | 0.080 |        0.080 |  0.080 |        0.080 |
| sigma0_4_1 |      0.050 | 0.025 |        0.025 |  0.025 |        0.025 |
| sigma0_2_2 |      1.000 | 0.853 |        0.853 |  0.853 |        0.853 |
| sigma0_3_2 |      0.050 | 0.039 |        0.039 |  0.039 |        0.039 |
| sigma0_4_2 |      0.100 | 0.098 |        0.098 |  0.098 |        0.098 |
| sigma0_3_3 |      0.100 | 0.090 |        0.090 |  0.090 |        0.090 |
| sigma0_4_3 |      0.030 | 0.019 |        0.019 |  0.019 |        0.019 |
| sigma0_4_4 |      0.100 | 0.090 |        0.090 |  0.090 |        0.090 |
| sigma0_5_5 |      0.498 | 0.505 |        0.505 |  0.505 |        0.505 |
| sigma0_6_5 |      0.166 | 0.225 |        0.225 |  0.225 |        0.225 |
| sigma0_6_6 |      0.468 | 0.581 |        0.581 |  0.581 |        0.581 |
| beta_5_5   |      0.400 | 0.433 |        0.433 |  0.433 |        0.433 |
| beta_5_6   |      0.100 | 0.099 |        0.099 |  0.099 |        0.099 |
| beta_6_5   |      0.150 | 0.156 |        0.156 |  0.156 |        0.156 |
| beta_6_6   |      0.300 | 0.339 |        0.339 |  0.339 |        0.339 |
| psi_5_5    |      0.400 | 0.399 |        0.399 |  0.399 |        0.399 |
| psi_6_5    |      0.100 | 0.094 |        0.094 |  0.094 |        0.094 |
| psi_6_6    |      0.400 | 0.405 |        0.405 |  0.405 |        0.405 |

Population values and the estimates of every method {.table}

## References

Chow, S.-M., Ho, M. R., Hamaker, E. L., & Dolan, C. V. (2010).
Equivalence and differences between structural equation modeling and
state-space modeling techniques. *Structural Equation Modeling: A
Multidisciplinary Journal*, *17*(2), 303–332.
<https://doi.org/10.1080/10705511003661553>

Curran, P. J., Howard, A. L., Bainter, S. A., Lane, S. T., & McGinley,
J. S. (2014). The separation of between-person and within-person
components of individual change over time: A latent curve model with
structured residuals. *Journal of Consulting and Clinical Psychology*,
*82*(5), 879–894. <https://doi.org/10.1037/a0035297>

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

Rosseel, Y. (2012). lavaan: An R package for structural equation
modeling. *Journal of Statistical Software*, *48*(2).
<https://doi.org/10.18637/jss.v048.i02>
