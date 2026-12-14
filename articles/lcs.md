# The Bivariate Dual Change Score Model

## Overview

Latent change score models describe change itself (McArdle, 2009). Take
vocabulary and reading comprehension measured once a year in children.
From one occasion to the next, each child’s vocabulary changes. In the
dual change score model, the change has two sources: a constant amount
each child gains every year (the slope), and an amount that depends on
where the child stood the year before (the self-feedback). In the
bivariate model, the change in one variable can also depend on the
previous level of the other variable (the coupling), for example, if
children with a larger vocabulary gain more in reading comprehension.

The dual change score model is usually fitted as a structural equation
model (SEM). It can also be written as a state space model: the true
levels of the two variables are latent states, and the slopes are latent
states that never change.

This tutorial does three things:

1.  It writes the bivariate dual change score model as a state space
    model.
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
\begin{array}{cccc} 1 & 0 & 0 & 0 \\\\ 0 & 1 & 0 & 0 \\\\ \end{array}
\right) \left( \begin{array}{c} \eta\_{1\_{i, t}} \\\\ \eta\_{2\_{i, t}}
\\\\ \eta\_{3\_{i, t}} \\\\ \eta\_{4\_{i, t}} \\\\ \end{array} \right) +
\left( \begin{array}{c} \varepsilon\_{1\_{i, t}} \\\\
\varepsilon\_{2\_{i, t}} \\\\ \end{array} \right), \quad \mathrm{with}
\quad \left( \begin{array}{c} \varepsilon\_{1\_{i, t}} \\\\
\varepsilon\_{2\_{i, t}} \\\\ \end{array} \right) \sim \mathcal{N}
\left( \boldsymbol{0}, \left( \begin{array}{cc} \theta\_{11} & 0 \\\\ 0
& \theta\_{22} \\\\ \end{array} \right) \right) where Y\_{1\_{i, t}} and
Y\_{2\_{i, t}} are the two observed variables at time t and individual
i, \eta\_{1\_{i, t}} and \eta\_{2\_{i, t}} are their true levels,
\eta\_{3\_{i, t}} and \eta\_{4\_{i, t}} are their slopes, and
\theta\_{11} and \theta\_{22} are the measurement error variances.

In words, each observed score is the true level plus measurement error.
The slopes have loadings of 0: they affect the scores only through the
change in the true levels.

The change in the true level of the first variable from occasion t - 1
to occasion t is \Delta \eta\_{1\_{i, t}} = \eta\_{3\_{i, t - 1}} +
b\_{1} \eta\_{1\_{i, t - 1}} + g\_{12} \eta\_{2\_{i, t - 1}} , and
similarly for the second variable, \Delta \eta\_{2\_{i, t}} =
\eta\_{4\_{i, t - 1}} + b\_{2} \eta\_{2\_{i, t - 1}} + g\_{21}
\eta\_{1\_{i, t - 1}}. The true level at occasion t is the previous true
level plus the change, \eta\_{1\_{i, t}} = \eta\_{1\_{i, t - 1}} +
\Delta \eta\_{1\_{i, t}}.

Writing the change into the level gives the dynamic structure \left(
\begin{array}{c} \eta\_{1\_{i, t}} \\\\ \eta\_{2\_{i, t}} \\\\
\eta\_{3\_{i, t}} \\\\ \eta\_{4\_{i, t}} \\\\ \end{array} \right) =
\left( \begin{array}{cccc} 1 + b\_{1} & g\_{12} & 1 & 0 \\\\ g\_{21} &
1 + b\_{2} & 0 & 1 \\\\ 0 & 0 & 1 & 0 \\\\ 0 & 0 & 0 & 1 \\\\
\end{array} \right) \left( \begin{array}{c} \eta\_{1\_{i, t - 1}} \\\\
\eta\_{2\_{i, t - 1}} \\\\ \eta\_{3\_{i, t - 1}} \\\\ \eta\_{4\_{i, t -
1}} \\\\ \end{array} \right) .

In words, b\_{1} and b\_{2} are the self-feedback effects: a negative
value means that individuals who stand higher gain less, so the levels
level off over time. g\_{12} is the coupling from the second variable to
the first: a positive value means that a higher level of the second
variable is followed by a larger gain in the first. g\_{21} is the
reverse. The slopes stay the same over time. As in most applications of
the model, there is no process noise: once the initial levels and the
slopes are set, the true trajectories are fixed.

The initial condition holds the means, variances, and covariances of the
initial true levels and the slopes, \boldsymbol{\eta}\_{i, 0} \sim
\mathcal{N} \left( \boldsymbol{\mu}\_{0}, \boldsymbol{\Sigma}\_{0}
\right) .

For example, a positive covariance between the initial level and the
slope of the same variable means that individuals who start higher also
tend to gain more each year.

### Diagrams

![Path diagram of the dual change score
model.](fig-vignettes-lcs-path.png)

Path diagram of the dual change score model.

The bivariate dual change score model as a path diagram, for the first
three occasions (t = 0, 1, 2). The true level at each occasion,
\eta\_{1} or \eta\_{2}, is the previous level plus the latent change
\Delta \eta\_{1} or \Delta \eta\_{2} (the arrows with a loading of 1).
Each change is the slope (\eta\_{3} or \eta\_{4}), plus the
self-feedback effect (b\_{1} or b\_{2}) of the previous level of the
same variable, plus the coupling effect (g\_{12} or g\_{21}) of the
previous level of the other variable. \varepsilon\_{1} and
\varepsilon\_{2} are the measurement errors, with variances \theta\_{11}
and \theta\_{22}. A loop on a variable is its variance and a curved
two-headed arrow a covariance. The initial levels and the slopes have
means (the arrows from the triangles (the constant 1)), variances
\sigma\_{11} to \sigma\_{44}, and all six covariances.

![State space form of the dual change score
model.](fig-vignettes-lcs-ssm.png)

State space form of the dual change score model.

The same model in state space form, for the first three occasions, with
every element of the state drawn. The latent changes are not states:
writing each change into the level gives the arrows 1 + b\_{1}, 1 +
b\_{2}, g\_{12}, and g\_{21} between the levels \eta\_{1, t} and
\eta\_{2, t}, and the arrows with a loading of 1 from the slopes. The
slopes are states with a transition of 1, so \eta\_{3, t} = \eta\_{3}
and \eta\_{4, t} = \eta\_{4} for all t. There is no process noise. At t
= 0, the initial condition \boldsymbol{\eta}\_{0} \sim \mathcal{N}
\left( \boldsymbol{\mu}\_{0}, \boldsymbol{\Sigma}\_{0} \right) gives the
means (the arrows from the triangles (the constant 1)) and all the
variances and covariances of the levels and the slopes at t = 0. In
matrix form, all the latent variables at one occasion form the state
vector \boldsymbol{\eta}\_{t}, and all the observed variables form
\boldsymbol{y}\_{t}: \boldsymbol{\beta} carries the state from one
occasion to the next, \boldsymbol{\Lambda} maps the state to the
observed variables, and \boldsymbol{\Theta} is the covariance matrix of
the measurement error \boldsymbol{\varepsilon}\_{t}.
[`SimSSMFixed()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMFixed.md)
takes `beta`, `lambda`, `mu0`, and the Cholesky factors of
\boldsymbol{\Theta} and \boldsymbol{\Sigma}\_{0} (`theta_l` and
`sigma0_l`); `psi_l` is a matrix of zeros.

## Data Generation

### Notation

Let t = 6 be the number of time points and n = 500 be the number of
individuals.

Let the self-feedback effects be b\_{1} = -0.2 and b\_{2} = -0.3, and
the coupling effects be g\_{12} = 0.1 and g\_{21} = 0.2, so that

\boldsymbol{\beta} = \left( \begin{array}{cccc} 0.8 & 0.1 & 1 & 0 \\\\
0.2 & 0.7 & 0 & 1 \\\\ 0 & 0 & 1 & 0 \\\\ 0 & 0 & 0 & 1 \\\\ \end{array}
\right) .

Let the initial condition be

\boldsymbol{\mu}\_{0} = \left( \begin{array}{c} 2 \\\\ 1 \\\\ 0.5 \\\\
0.4 \\\\ \end{array} \right) \quad \mathrm{and,} \quad
\boldsymbol{\Sigma}\_{0} = \left( \begin{array}{cccc} 1 & 0.3 & 0.15 &
0.05 \\\\ 0.3 & 1 & 0.05 & 0.15 \\\\ 0.15 & 0.05 & 0.25 & 0.05 \\\\ 0.05
& 0.15 & 0.05 & 0.25 \\\\ \end{array} \right) ,

and the measurement error variances be \theta\_{11} = 0.2 and
\theta\_{22} = 0.2.

### R Function Arguments

The simulation functions take covariance matrices as lower triangular
Cholesky factors (the arguments ending in `_l`). There is no process
noise, so `psi` and `psi_l` are zero matrices.

\
`n`\
`#> [1] 500`\
`time`\
`#> [1] 6`\
`mu0`\
`#> [1] 2.0 1.0 0.5 0.4`\
`sigma0`\
`#>      [,1] [,2] [,3] [,4]`\
`#> [1,] 1.00 0.30 0.15 0.05`\
`#> [2,] 0.30 1.00 0.05 0.15`\
`#> [3,] 0.15 0.05 0.25 0.05`\
`#> [4,] 0.05 0.15 0.05 0.25`\
`sigma0_l`` ``# sigma0_l <- t(chol(sigma0))`\
`#>      [,1]        [,2]       [,3]      [,4]`\
`#> [1,] 1.00 0.000000000 0.00000000 0.0000000`\
`#> [2,] 0.30 0.953939201 0.00000000 0.0000000`\
`#> [3,] 0.15 0.005241424 0.47694080 0.0000000`\
`#> [4,] 0.05 0.141518453 0.08755435 0.4688355`\
`alpha`\
`#> [1] 0 0 0 0`\
`beta`\
`#>      [,1] [,2] [,3] [,4]`\
`#> [1,]  0.8  0.1    1    0`\
`#> [2,]  0.2  0.7    0    1`\
`#> [3,]  0.0  0.0    1    0`\
`#> [4,]  0.0  0.0    0    1`\
`psi`\
`#>      [,1] [,2] [,3] [,4]`\
`#> [1,]    0    0    0    0`\
`#> [2,]    0    0    0    0`\
`#> [3,]    0    0    0    0`\
`#> [4,]    0    0    0    0`\
`psi_l`\
`#>      [,1] [,2] [,3] [,4]`\
`#> [1,]    0    0    0    0`\
`#> [2,]    0    0    0    0`\
`#> [3,]    0    0    0    0`\
`#> [4,]    0    0    0    0`\
`nu`\
`#> [1] 0 0`\
`lambda`\
`#>      [,1] [,2] [,3] [,4]`\
`#> [1,]    1    0    0    0`\
`#> [2,]    0    1    0    0`\
`theta`\
`#>      [,1] [,2]`\
`#> [1,]  0.2  0.0`\
`#> [2,]  0.0  0.2`\
`theta_l`` ``# theta_l <- t(chol(theta))`\
`#>           [,1]      [,2]`\
`#> [1,] 0.4472136 0.0000000`\
`#> [2,] 0.0000000 0.4472136`

### Visualizing the Dynamics Without Measurement Error (n = 5 with Different Initial Condition)

Without measurement error, each individual’s true levels follow smooth
curves that bend as the self-feedback slows the gains.

![](fig-vignettes-lcs-no-error-lcs-1.png)![](fig-vignettes-lcs-no-error-lcs-2.png)

### Using the `SimSSMFixed` Function from the `simStateSpace` Package to Simulate Data

Now we add the measurement error and simulate the full data set.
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
`#>   id time       y1           y2`\
`#> 1  1    0 1.239124 -0.034741096`\
`#> 2  1    1 2.372287 -0.050275519`\
`#> 3  1    2 2.550748 -0.363167146`\
`#> 4  1    3 3.417814 -0.164406246`\
`#> 5  1    4 3.685087  0.007406512`\
`#> 6  1    5 3.473986 -0.348501993`\
[`summary`](https://rdrr.io/r/base/summary.html)`(``data``)`\
`#>        id             time           y1               y2        `\
`#>  Min.   :  1.0   Min.   :0.0   Min.   :-2.894   Min.   :-3.586  `\
`#>  1st Qu.:125.8   1st Qu.:1.0   1st Qu.: 1.472   1st Qu.: 0.766  `\
`#>  Median :250.5   Median :2.5   Median : 2.395   Median : 1.813  `\
`#>  Mean   :250.5   Mean   :2.5   Mean   : 2.479   Mean   : 1.885  `\
`#>  3rd Qu.:375.2   3rd Qu.:4.0   3rd Qu.: 3.380   3rd Qu.: 2.875  `\
`#>  Max.   :500.0   Max.   :5.0   Max.   : 8.679   Max.   : 8.771`\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``sim``)`

![](fig-vignettes-lcs-error-lcs-1.png)![](fig-vignettes-lcs-error-lcs-2.png)

### The Same Matrices from `LCS2SSM()`

[`LCS2SSM()`](https://jeksterslab.github.io/simStateSpace/reference/LCS2SSM.md)
builds the state space matrices above from the parameters of the model:
the initial levels and slopes, the self-feedback and coupling effects,
and the measurement error. It returns the arguments of
[`SimSSMFixed()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMFixed.md),
the names of the states, and which states carry the lagged effects
(`dynamic`).

\
`ssm`` ``<-`` `[`LCS2SSM`](https://jeksterslab.github.io/simStateSpace/reference/LCS2SSM.md)`(`\
`  mu0 ``=`` ``mu0``,`\
`  sigma0_l ``=`` ``sigma0_l``,`\
`  b ``=`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(``data ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``-``0.2``, ``0.2``, ``0.1``, ``-``0.3``)``, nrow ``=`` ``2``)``,`\
`  theta_l ``=`` `[`t`](https://rdrr.io/r/base/t.html)`(`[`chol`](https://rdrr.io/r/base/chol.html)`(`[`diag`](https://rdrr.io/r/base/diag.html)`(`[`c`](https://rdrr.io/r/base/c.html)`(``0.2``, ``0.2``)``)``)``)`\
`)`\
`ssm`\
`#> `\
`#> State space form of the model: lcs `\
`#> `\
`#> States: level_1, level_2, slope_1, slope_2 `\
`#> Dynamic states: level_1, level_2 `\
`#> `\
`#> mu0`\
`#> level_1 level_2 slope_1 slope_2 `\
`#>     2.0     1.0     0.5     0.4 `\
`#> `\
`#> sigma0_l`\
`#>         level_1 level_2 slope_1 slope_2`\
`#> level_1    1.00  0.0000  0.0000  0.0000`\
`#> level_2    0.30  0.9539  0.0000  0.0000`\
`#> slope_1    0.15  0.0052  0.4769  0.0000`\
`#> slope_2    0.05  0.1415  0.0876  0.4688`\
`#> `\
`#> alpha`\
`#> level_1 level_2 slope_1 slope_2 `\
`#>       0       0       0       0 `\
`#> `\
`#> beta`\
`#>         level_1 level_2 slope_1 slope_2`\
`#> level_1     0.8     0.1       1       0`\
`#> level_2     0.2     0.7       0       1`\
`#> slope_1     0.0     0.0       1       0`\
`#> slope_2     0.0     0.0       0       1`\
`#> `\
`#> psi_l`\
`#>         level_1 level_2 slope_1 slope_2`\
`#> level_1       0       0       0       0`\
`#> level_2       0       0       0       0`\
`#> slope_1       0       0       0       0`\
`#> slope_2       0       0       0       0`\
`#> `\
`#> nu`\
`#> y_1 y_2 `\
`#>   0   0 `\
`#> `\
`#> lambda`\
`#>     level_1 level_2 slope_1 slope_2`\
`#> y_1       1       0       0       0`\
`#> y_2       0       1       0       0`\
`#> `\
`#> theta_l`\
`#>        y_1    y_2`\
`#> y_1 0.4472 0.0000`\
`#> y_2 0.0000 0.4472`\
[`all.equal`](https://rdrr.io/r/base/all.equal.html)`(`\
`  target ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(``mu0``, ``sigma0_l``, ``alpha``, ``beta``, ``psi_l``, ``nu``, ``lambda``, ``theta_l``)``,`\
`  current ``=`` `[`unclass`](https://rdrr.io/r/base/class.html)`(``ssm``)``[`\
`    `[`c`](https://rdrr.io/r/base/c.html)`(``"mu0"``, ``"sigma0_l"``, ``"alpha"``, ``"beta"``, ``"psi_l"``, ``"nu"``, ``"lambda"``, ``"theta_l"``)`\
`  ``]``,`\
`  check.attributes ``=`` ``FALSE`\
`)`\
`#> [1] TRUE`

[`SimSSMLCS()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMLCS.md)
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
and the noise. Each parameter gets a name (for example, `g_1_2` for
g\_{12}), and the same name used in two places means one shared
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

The means, variances, and covariances of the initial true levels and the
slopes are all estimated.

\
`dynr_initial`` ``<-`` ``dynr``::`[`prep.initial`](https://rdrr.io/pkg/dynr/man/prep.initial.html)`(`\
`  values.inistate ``=`` ``mu0``,`\
`  params.inistate ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"mu0_1_1"``, ``"mu0_2_1"``, ``"mu0_3_1"``, ``"mu0_4_1"``)``,`\
`  values.inicov ``=`` ``sigma0``,`\
`  params.inicov ``=`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(`\
`    data ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(`\
`      ``"sigma0_1_1"``, ``"sigma0_2_1"``, ``"sigma0_3_1"``, ``"sigma0_4_1"``,`\
`      ``"sigma0_2_1"``, ``"sigma0_2_2"``, ``"sigma0_3_2"``, ``"sigma0_4_2"``,`\
`      ``"sigma0_3_1"``, ``"sigma0_3_2"``, ``"sigma0_3_3"``, ``"sigma0_4_3"``,`\
`      ``"sigma0_4_1"``, ``"sigma0_4_2"``, ``"sigma0_4_3"``, ``"sigma0_4_4"`\
`    ``)``,`\
`    nrow ``=`` ``4`\
`  ``)`\
`)`

#### Prepare Measurement Model

The loadings are fixed.

\
`dynr_measurement`` ``<-`` ``dynr``::`[`prep.measurement`](https://rdrr.io/pkg/dynr/man/prep.measurement.html)`(`\
`  values.load ``=`` ``lambda``,`\
`  params.load ``=`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(``data ``=`` ``"fixed"``, nrow ``=`` ``2``, ncol ``=`` ``4``)``,`\
`  state.names ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"eta_1"``, ``"eta_2"``, ``"eta_3"``, ``"eta_4"``)``,`\
`  obs.names ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"y1"``, ``"y2"``)`\
`)`

#### Prepare Dynamic Process

The first two formulas read as “the new true level is the previous level
plus the change”, with the change made of the slope, the self-feedback,
and the coupling. The slopes carry over unchanged.

\
`dynr_dynamics`` ``<-`` ``dynr``::`[`prep.formulaDynamics`](https://rdrr.io/pkg/dynr/man/prep.formulaDynamics.html)`(`\
`  formula ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(`\
`    ``eta_1`` ``~`` ``eta_1`` ``+`` ``eta_3`` ``+`` ``b_1`` ``*`` ``eta_1`` ``+`` ``g_1_2`` ``*`` ``eta_2``,`\
`    ``eta_2`` ``~`` ``eta_2`` ``+`` ``eta_4`` ``+`` ``b_2`` ``*`` ``eta_2`` ``+`` ``g_2_1`` ``*`` ``eta_1``,`\
`    ``eta_3`` ``~`` ``eta_3``,`\
`    ``eta_4`` ``~`` ``eta_4`\
`  ``)``,`\
`  startval ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(`\
`    b_1 ``=`` ``b_1``, b_2 ``=`` ``b_2``,`\
`    g_1_2 ``=`` ``g_1_2``, g_2_1 ``=`` ``g_2_1`\
`  ``)``,`\
`  isContinuousTime ``=`` ``FALSE`\
`)`

#### Prepare Process Noise

The process noise is fixed at zero, and the two measurement error
variances are estimated.

\
`dynr_noise`` ``<-`` ``dynr``::`[`prep.noise`](https://rdrr.io/pkg/dynr/man/prep.noise.html)`(`\
`  values.latent ``=`` ``psi``,`\
`  params.latent ``=`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(``data ``=`` ``"fixed"``, nrow ``=`` ``4``, ncol ``=`` ``4``)``,`\
`  values.observed ``=`` ``theta``,`\
`  params.observed ``=`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(`\
`    data ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(`\
`      ``"theta_1_1"``, ``"fixed"``,`\
`      ``"fixed"``, ``"theta_2_2"`\
`    ``)``,`\
`    nrow ``=`` ``2`\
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
`  outfile ``=`` ``"lcs.c"`\
`)`

The plot below shows the model equations with the parameter names.

![](fig-vignettes-lcs-model-lcs-1.png)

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
`#> Original fitted parameters:  -0.2183067 -0.3054873 0.1117436 0.203712 -1.643679 `\
`#> -1.58883 1.990294 0.9353219 0.5188966 0.3798772 0.0180444 0.2599307 0.1494071 `\
`#> 0.02961067 -0.02277997 -0.0008921226 0.1697186 -1.439979 0.108376 -1.432811 `\
`#> `\
`#> Transformed fitted parameters:  -0.2183067 -0.3054873 0.1117436 0.203712 `\
`#> 0.1932677 0.2041643 1.990294 0.9353219 0.5188966 0.3798772 1.018208 0.2646635 `\
`#> 0.1521276 0.03014983 1.046272 0.03867059 0.173733 0.2596624 0.03003442 `\
`#> 0.2704685 `\
`#> `\
`#> Doing end processing`\
`#> Successful trial`\
`#> Total Time: 14.86438 `\
`#> Backend Time: 14.50017`

#### Summary

The summary lists each estimate with its standard error, t value,
confidence interval, and p value.

\
[`summary`](https://rdrr.io/r/base/summary.html)`(``results``)`\
`#> Coefficients:`\
`#>             Estimate Std. Error t value  ci.lower  ci.upper            Pr(>|t|)`\
`#> b_1        -0.218307   0.019344 -11.286 -0.256220 -0.180394 <0.0000000000000002`\
`#> b_2        -0.305487   0.016200 -18.857 -0.337240 -0.273735 <0.0000000000000002`\
`#> g_1_2       0.111744   0.015884   7.035  0.080612  0.142875 <0.0000000000000002`\
`#> g_2_1       0.203712   0.019592  10.398  0.165312  0.242112 <0.0000000000000002`\
`#> theta_1_1   0.193268   0.006128  31.541  0.181258  0.205277 <0.0000000000000002`\
`#> theta_2_2   0.204164   0.006498  31.420  0.191429  0.216900 <0.0000000000000002`\
`#> mu0_1_1     1.990294   0.048321  41.189  1.895586  2.085002 <0.0000000000000002`\
`#> mu0_2_1     0.935322   0.049251  18.991  0.838792  1.031852 <0.0000000000000002`\
`#> mu0_3_1     0.518897   0.041610  12.470  0.437342  0.600452 <0.0000000000000002`\
`#> mu0_4_1     0.379877   0.042307   8.979  0.296957  0.462797 <0.0000000000000002`\
`#> sigma0_1_1  1.018208   0.072506  14.043  0.876099  1.160317 <0.0000000000000002`\
`#> sigma0_2_1  0.264664   0.053386   4.958  0.160028  0.369299 <0.0000000000000002`\
`#> sigma0_3_1  0.152128   0.027607   5.510  0.098019  0.206236 <0.0000000000000002`\
`#> sigma0_4_1  0.030150   0.029664   1.016 -0.027990  0.088290              0.1548`\
`#> sigma0_2_2  1.046272   0.075596  13.840  0.898107  1.194436 <0.0000000000000002`\
`#> sigma0_3_2  0.038671   0.028038   1.379 -0.016282  0.093623              0.0840`\
`#> sigma0_4_2  0.173733   0.028224   6.156  0.118416  0.229050 <0.0000000000000002`\
`#> sigma0_3_3  0.259662   0.024633  10.541  0.211383  0.307942 <0.0000000000000002`\
`#> sigma0_4_3  0.030034   0.016853   1.782 -0.002996  0.063065              0.0374`\
`#> sigma0_4_4  0.270468   0.022913  11.804  0.225559  0.315378 <0.0000000000000002`\
`#>               `\
`#> b_1        ***`\
`#> b_2        ***`\
`#> g_1_2      ***`\
`#> g_2_1      ***`\
`#> theta_1_1  ***`\
`#> theta_2_2  ***`\
`#> mu0_1_1    ***`\
`#> mu0_2_1    ***`\
`#> mu0_3_1    ***`\
`#> mu0_4_1    ***`\
`#> sigma0_1_1 ***`\
`#> sigma0_2_1 ***`\
`#> sigma0_3_1 ***`\
`#> sigma0_4_1    `\
`#> sigma0_2_2 ***`\
`#> sigma0_3_2 .  `\
`#> sigma0_4_2 ***`\
`#> sigma0_3_3 ***`\
`#> sigma0_4_3 *  `\
`#> sigma0_4_4 ***`\
`#> ---`\
`#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1`\
`#> `\
`#> -2 log-likelihood value at convergence = 12997.75`\
`#> AIC = 13037.75`\
`#> BIC = 13157.88`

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

The matrices of the model, with the dynr labels. The transition matrix
is a fixed part (each level carries over and adds its slope) plus the
self-feedback and coupling effects, so `A` is an algebra, the sum of the
two. There is no process noise (`Q` is zero).

\
`observed`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"y1"``, ``"y2"``)`\
`states`` ``<-`` `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"eta_"``, ``1``:``4``)`\
`feedback`` ``<-`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(``data ``=`` ``0``, nrow ``=`` ``4``, ncol ``=`` ``4``)`\
`feedback``[``1``:``2``, ``1``:``2``]`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``b_1``, ``g_2_1``, ``g_1_2``, ``b_2``)`\
`labels_feedback`` ``<-`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(``data ``=`` ``NA_character_``, nrow ``=`` ``4``, ncol ``=`` ``4``)`\
`labels_feedback``[``1``:``2``, ``1``:``2``]`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"b_1"``, ``"g_2_1"``, ``"g_1_2"``, ``"b_2"``)`\
`labels_sigma0`` ``<-`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(`\
`  data ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(`\
`    ``"sigma0_1_1"``, ``"sigma0_2_1"``, ``"sigma0_3_1"``, ``"sigma0_4_1"``,`\
`    ``"sigma0_2_1"``, ``"sigma0_2_2"``, ``"sigma0_3_2"``, ``"sigma0_4_2"``,`\
`    ``"sigma0_3_1"``, ``"sigma0_3_2"``, ``"sigma0_3_3"``, ``"sigma0_4_3"``,`\
`    ``"sigma0_4_1"``, ``"sigma0_4_2"``, ``"sigma0_4_3"``, ``"sigma0_4_4"`\
`  ``)``,`\
`  nrow ``=`` ``4`\
`)`\
`mx_carry`` ``<-`` ``OpenMx``::`[`mxMatrix`](https://rdrr.io/pkg/OpenMx/man/mxMatrix.html)`(`\
`  type ``=`` ``"Full"``,`\
`  nrow ``=`` ``4``,`\
`  ncol ``=`` ``4``,`\
`  free ``=`` ``FALSE``,`\
`  values ``=`` ``beta`` ``-`` ``feedback``,`\
`  name ``=`` ``"carry"`\
`)`\
`mx_feedback`` ``<-`` ``OpenMx``::`[`mxMatrix`](https://rdrr.io/pkg/OpenMx/man/mxMatrix.html)`(`\
`  type ``=`` ``"Full"``,`\
`  nrow ``=`` ``4``,`\
`  ncol ``=`` ``4``,`\
`  free ``=`` ``!`[`is.na`](https://rdrr.io/r/base/NA.html)`(``labels_feedback``)``,`\
`  values ``=`` ``feedback``,`\
`  labels ``=`` ``labels_feedback``,`\
`  name ``=`` ``"feedback"`\
`)`\
`mx_a`` ``<-`` ``OpenMx``::`[`mxAlgebra`](https://rdrr.io/pkg/OpenMx/man/mxAlgebra.html)`(`\
`  expression ``=`` ``carry`` ``+`` ``feedback``,`\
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
`  free ``=`` ``FALSE``,`\
`  values ``=`` ``psi``,`\
`  name ``=`` ``"Q"`\
`)`\
`mx_r`` ``<-`` ``OpenMx``::`[`mxMatrix`](https://rdrr.io/pkg/OpenMx/man/mxMatrix.html)`(`\
`  type ``=`` ``"Full"``,`\
`  nrow ``=`` ``2``,`\
`  ncol ``=`` ``2``,`\
`  free ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``TRUE``, ``FALSE``, ``FALSE``, ``TRUE``)``,`\
`  values ``=`` ``theta``,`\
`  labels ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"theta_1_1"``, ``NA``, ``NA``, ``"theta_2_2"``)``,`\
`  name ``=`` ``"R"`\
`)`\
`mx_mu0`` ``<-`` ``OpenMx``::`[`mxMatrix`](https://rdrr.io/pkg/OpenMx/man/mxMatrix.html)`(`\
`  type ``=`` ``"Full"``,`\
`  nrow ``=`` ``4``,`\
`  ncol ``=`` ``1``,`\
`  free ``=`` ``TRUE``,`\
`  values ``=`` ``mu0``,`\
`  labels ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"mu0_1_1"``, ``"mu0_2_1"``, ``"mu0_3_1"``, ``"mu0_4_1"``)``,`\
`  name ``=`` ``"mu0"`\
`)`\
`mx_sigma0`` ``<-`` ``OpenMx``::`[`mxMatrix`](https://rdrr.io/pkg/OpenMx/man/mxMatrix.html)`(`\
`  type ``=`` ``"Full"``,`\
`  nrow ``=`` ``4``,`\
`  ncol ``=`` ``4``,`\
`  free ``=`` ``TRUE``,`\
`  values ``=`` ``sigma0``,`\
`  labels ``=`` ``labels_sigma0``,`\
`  name ``=`` ``"sigma0"`\
`)`

Each individual gets a group. Every group has the same expectation,
whose matrices are those of the parent model (`lcs.A`, and so on), and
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
  A = "lcs.A",
  B = "lcs.B",
  C = "lcs.C",
  D = "lcs.D",
  Q = "lcs.Q",
  R = "lcs.R",
  x0 = "lcs.x0",
  P0 = "lcs.P0",
  u = "lcs.u"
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
  name = "lcs",
  mx_carry,
  mx_feedback,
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
Fit attempt 0, fit=12997.7502660948, new current best! (was 13007.3374734778)
                                                                             
#> 
#>  Solution found!  Final fit=12997.75 (started at 13007.337)  (1 attempt(s): 1 valid, 0 errors)
summary(fit_mx_ssm)
#> Summary of lcs 
#>  
#> free parameters:
#>          name   matrix row col    Estimate   Std.Error A
#> 1         b_1 feedback   1   1 -0.21816800 0.019351853  
#> 2       g_2_1 feedback   2   1  0.20377913 0.019599963  
#> 3       g_1_2 feedback   1   2  0.11174587 0.015889622  
#> 4         b_2 feedback   2   2 -0.30545579 0.016205820  
#> 5   theta_1_1        R   1   1  0.19326285 0.006127612  
#> 6   theta_2_2        R   2   2  0.20416507 0.006497751  
#> 7     mu0_1_1      mu0   1   1  1.99043368 0.048324323  
#> 8     mu0_2_1      mu0   2   1  0.93548673 0.049254614  
#> 9     mu0_3_1      mu0   3   1  0.51864688 0.041612977  
#> 10    mu0_4_1      mu0   4   1  0.37968306 0.042306769  
#> 11 sigma0_1_1   sigma0   1   1  1.01826799 0.072537348  
#> 12 sigma0_2_1   sigma0   2   1  0.26473318 0.053390280  
#> 13 sigma0_3_1   sigma0   3   1  0.15205683 0.027600594  
#> 14 sigma0_4_1   sigma0   4   1  0.03014070 0.029663740  
#> 15 sigma0_2_2   sigma0   2   2  1.04642491 0.075644678  
#> 16 sigma0_3_2   sigma0   3   2  0.03864752 0.028036154  
#> 17 sigma0_4_2   sigma0   4   2  0.17376617 0.028223395  
#> 18 sigma0_3_3   sigma0   3   3  0.25952649 0.024631434  
#> 19 sigma0_4_3   sigma0   4   3  0.03000676 0.016851797  
#> 20 sigma0_4_4   sigma0   4   4  0.27040859 0.022912697  
#> 
#> Model Statistics: 
#>                |  Parameters  |  Degrees of Freedom  |  Fit (-2lnL units)
#>        Model:             20                   5980              12997.75
#>    Saturated:             NA                     NA                    NA
#> Independence:             NA                     NA                    NA
#> Number of observations/statistics: 3000/6000
#> 
#> Information Criteria: 
#>       |  df Penalty  |  Parameters Penalty  |  Sample-Size Adjusted
#> AIC:        1037.75               13037.75                 13038.03
#> BIC:      -34880.33               13157.88                 13094.33
#> To get additional fit indices, see help(mxRefModels)
#> timestamp: 2026-12-14 00:08:55 
#> Wall clock time: 10.19763 secs 
#> optimizer:  SLSQP 
#> OpenMx version number: 2.23.3 
#> Need help?  See help(mxSummary)
```

### lavaan: Structural Equation Model

The same model in SEM form, fitted with `lavaan`, should give nearly the
same estimates. In SEM, each variable at each occasion is a separate
observed variable in one row per individual (wide format). Each observed
score has a true-level factor; each true level after the first is the
previous true level plus a change factor; and each change factor is the
slope plus the self-feedback and coupling effects.

#### Wide Data Set

[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) with
`long = FALSE` returns the data in wide format.

\
`data_wide`` ``<-`` `[`as.data.frame`](https://rdrr.io/r/base/as.data.frame.html)`(``sim``, long ``=`` ``FALSE``)`\
[`head`](https://rdrr.io/r/utils/head.html)`(``data_wide``)`\
`#>   id     y1_0       y2_0     y1_1        y2_1     y1_2        y2_2     y1_3`\
`#> 1  1 1.239124 -0.0347411 2.372287 -0.05027552 2.550748 -0.36316715 3.417814`\
`#> 2  2 1.414760 -1.7045943 1.880544 -0.62495355 2.246019 -0.23016644 1.492737`\
`#> 3  3 1.076995  1.6913778 2.687536  2.38251121 3.147829  3.29079426 3.582296`\
`#> 4  4 3.371977  0.2882310 2.850104  1.22590392 2.501115  1.20157000 2.255159`\
`#> 5  5 2.953999  0.3501444 1.791110 -0.73608084 1.715968  0.05072464 1.850961`\
`#> 6  6 1.076737 -1.5194131 0.735993  1.07098420 1.650132  1.57132134 2.070286`\
`#>         y2_3     y1_4         y2_4     y1_5       y2_5`\
`#> 1 -0.1644062 3.685087  0.007406512 3.473986 -0.3485020`\
`#> 2 -0.7540751 1.117000  0.347719984 1.811812  0.3486327`\
`#> 3  4.0998228 4.878402  4.993348339 4.269622  4.8999756`\
`#> 4  1.7383942 2.659687  1.991782688 2.388665  2.2080090`\
`#> 5 -0.8198842 1.300108 -1.526556346 1.172956 -0.7951067`\
`#> 6  1.7259835 1.860267  1.958970444 1.452103  2.4188041`

#### Model

The model has the same structure for every occasion, so we write it with
[`paste0()`](https://rdrr.io/r/base/paste.html). The parameter labels
match the dynr names. Giving the self-feedback and coupling effects and
the measurement error variances the same label on every occasion
constrains them to be equal over time, as in the state space model.

\
`waves`` ``<-`` ``0``:``(``time`` ``-`` ``1``)`\
`now`` ``<-`` ``waves``[``-``1``]`\
`before`` ``<-`` ``waves``[``-``time``]`\
`model`` ``<-`` `[`paste`](https://rdrr.io/r/base/paste.html)`(`\
`  `[`c`](https://rdrr.io/r/base/c.html)`(`\
`    ``"# true levels"``,`\
`    `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"l1_"``, ``waves``, ``" =~ 1 * y1_"``, ``waves``)``,`\
`    `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"l2_"``, ``waves``, ``" =~ 1 * y2_"``, ``waves``)``,`\
`    ``"# each true level is the previous level plus the change"``,`\
`    `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"l1_"``, ``now``, ``" ~ 1 * l1_"``, ``before``)``,`\
`    `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"l2_"``, ``now``, ``" ~ 1 * l2_"``, ``before``)``,`\
`    `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"l1_"``, ``now``, ``" ~~ 0 * l1_"``, ``now``)``,`\
`    `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"l2_"``, ``now``, ``" ~~ 0 * l2_"``, ``now``)``,`\
`    `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"d1_"``, ``now``, ``" =~ 1 * l1_"``, ``now``)``,`\
`    `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"d2_"``, ``now``, ``" =~ 1 * l2_"``, ``now``)``,`\
`    ``"# the change: self-feedback and coupling"``,`\
`    `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"d1_"``, ``now``, ``" ~ b_1 * l1_"``, ``before``, ``" + g_1_2 * l2_"``, ``before``)``,`\
`    `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"d2_"``, ``now``, ``" ~ b_2 * l2_"``, ``before``, ``" + g_2_1 * l1_"``, ``before``)``,`\
`    `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"d1_"``, ``now``, ``" ~~ 0 * d1_"``, ``now``)``,`\
`    `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"d2_"``, ``now``, ``" ~~ 0 * d2_"``, ``now``)``,`\
`    ``"# the change: slopes"``,`\
`    `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"s1 =~ "``, `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"1 * d1_"``, ``now``, collapse ``=`` ``" + "``)``)``,`\
`    `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"s2 =~ "``, `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"1 * d2_"``, ``now``, collapse ``=`` ``" + "``)``)``,`\
`    ``"# initial true levels and slopes: means"``,`\
`    ``"l1_0 ~ mu0_1_1 * 1"``,`\
`    ``"l2_0 ~ mu0_2_1 * 1"``,`\
`    ``"s1 ~ mu0_3_1 * 1"``,`\
`    ``"s2 ~ mu0_4_1 * 1"``,`\
`    ``"# initial true levels and slopes: variances and covariances"``,`\
`    ``"l1_0 ~~ sigma0_1_1 * l1_0"``,`\
`    ``"l2_0 ~~ sigma0_2_2 * l2_0"``,`\
`    ``"s1 ~~ sigma0_3_3 * s1"``,`\
`    ``"s2 ~~ sigma0_4_4 * s2"``,`\
`    ``"l1_0 ~~ sigma0_2_1 * l2_0"``,`\
`    ``"l1_0 ~~ sigma0_3_1 * s1"``,`\
`    ``"l1_0 ~~ sigma0_4_1 * s2"``,`\
`    ``"l2_0 ~~ sigma0_3_2 * s1"``,`\
`    ``"l2_0 ~~ sigma0_4_2 * s2"``,`\
`    ``"s1 ~~ sigma0_4_3 * s2"``,`\
`    ``"# measurement error variances, equal over time; no observed intercepts"``,`\
`    `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"y1_"``, ``waves``, ``" ~~ theta_1_1 * y1_"``, ``waves``)``,`\
`    `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"y2_"``, ``waves``, ``" ~~ theta_2_2 * y2_"``, ``waves``)``,`\
`    `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"y1_"``, ``waves``, ``" ~ 0 * 1"``)``,`\
`    `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"y2_"``, ``waves``, ``" ~ 0 * 1"``)`\
`  ``)``,`\
`  collapse ``=`` ``"\n"`\
`)`\
[`cat`](https://rdrr.io/r/base/cat.html)`(``model``)`\
`#> # true levels`\
`#> l1_0 =~ 1 * y1_0`\
`#> l1_1 =~ 1 * y1_1`\
`#> l1_2 =~ 1 * y1_2`\
`#> l1_3 =~ 1 * y1_3`\
`#> l1_4 =~ 1 * y1_4`\
`#> l1_5 =~ 1 * y1_5`\
`#> l2_0 =~ 1 * y2_0`\
`#> l2_1 =~ 1 * y2_1`\
`#> l2_2 =~ 1 * y2_2`\
`#> l2_3 =~ 1 * y2_3`\
`#> l2_4 =~ 1 * y2_4`\
`#> l2_5 =~ 1 * y2_5`\
`#> # each true level is the previous level plus the change`\
`#> l1_1 ~ 1 * l1_0`\
`#> l1_2 ~ 1 * l1_1`\
`#> l1_3 ~ 1 * l1_2`\
`#> l1_4 ~ 1 * l1_3`\
`#> l1_5 ~ 1 * l1_4`\
`#> l2_1 ~ 1 * l2_0`\
`#> l2_2 ~ 1 * l2_1`\
`#> l2_3 ~ 1 * l2_2`\
`#> l2_4 ~ 1 * l2_3`\
`#> l2_5 ~ 1 * l2_4`\
`#> l1_1 ~~ 0 * l1_1`\
`#> l1_2 ~~ 0 * l1_2`\
`#> l1_3 ~~ 0 * l1_3`\
`#> l1_4 ~~ 0 * l1_4`\
`#> l1_5 ~~ 0 * l1_5`\
`#> l2_1 ~~ 0 * l2_1`\
`#> l2_2 ~~ 0 * l2_2`\
`#> l2_3 ~~ 0 * l2_3`\
`#> l2_4 ~~ 0 * l2_4`\
`#> l2_5 ~~ 0 * l2_5`\
`#> d1_1 =~ 1 * l1_1`\
`#> d1_2 =~ 1 * l1_2`\
`#> d1_3 =~ 1 * l1_3`\
`#> d1_4 =~ 1 * l1_4`\
`#> d1_5 =~ 1 * l1_5`\
`#> d2_1 =~ 1 * l2_1`\
`#> d2_2 =~ 1 * l2_2`\
`#> d2_3 =~ 1 * l2_3`\
`#> d2_4 =~ 1 * l2_4`\
`#> d2_5 =~ 1 * l2_5`\
`#> # the change: self-feedback and coupling`\
`#> d1_1 ~ b_1 * l1_0 + g_1_2 * l2_0`\
`#> d1_2 ~ b_1 * l1_1 + g_1_2 * l2_1`\
`#> d1_3 ~ b_1 * l1_2 + g_1_2 * l2_2`\
`#> d1_4 ~ b_1 * l1_3 + g_1_2 * l2_3`\
`#> d1_5 ~ b_1 * l1_4 + g_1_2 * l2_4`\
`#> d2_1 ~ b_2 * l2_0 + g_2_1 * l1_0`\
`#> d2_2 ~ b_2 * l2_1 + g_2_1 * l1_1`\
`#> d2_3 ~ b_2 * l2_2 + g_2_1 * l1_2`\
`#> d2_4 ~ b_2 * l2_3 + g_2_1 * l1_3`\
`#> d2_5 ~ b_2 * l2_4 + g_2_1 * l1_4`\
`#> d1_1 ~~ 0 * d1_1`\
`#> d1_2 ~~ 0 * d1_2`\
`#> d1_3 ~~ 0 * d1_3`\
`#> d1_4 ~~ 0 * d1_4`\
`#> d1_5 ~~ 0 * d1_5`\
`#> d2_1 ~~ 0 * d2_1`\
`#> d2_2 ~~ 0 * d2_2`\
`#> d2_3 ~~ 0 * d2_3`\
`#> d2_4 ~~ 0 * d2_4`\
`#> d2_5 ~~ 0 * d2_5`\
`#> # the change: slopes`\
`#> s1 =~ 1 * d1_1 + 1 * d1_2 + 1 * d1_3 + 1 * d1_4 + 1 * d1_5`\
`#> s2 =~ 1 * d2_1 + 1 * d2_2 + 1 * d2_3 + 1 * d2_4 + 1 * d2_5`\
`#> # initial true levels and slopes: means`\
`#> l1_0 ~ mu0_1_1 * 1`\
`#> l2_0 ~ mu0_2_1 * 1`\
`#> s1 ~ mu0_3_1 * 1`\
`#> s2 ~ mu0_4_1 * 1`\
`#> # initial true levels and slopes: variances and covariances`\
`#> l1_0 ~~ sigma0_1_1 * l1_0`\
`#> l2_0 ~~ sigma0_2_2 * l2_0`\
`#> s1 ~~ sigma0_3_3 * s1`\
`#> s2 ~~ sigma0_4_4 * s2`\
`#> l1_0 ~~ sigma0_2_1 * l2_0`\
`#> l1_0 ~~ sigma0_3_1 * s1`\
`#> l1_0 ~~ sigma0_4_1 * s2`\
`#> l2_0 ~~ sigma0_3_2 * s1`\
`#> l2_0 ~~ sigma0_4_2 * s2`\
`#> s1 ~~ sigma0_4_3 * s2`\
`#> # measurement error variances, equal over time; no observed intercepts`\
`#> y1_0 ~~ theta_1_1 * y1_0`\
`#> y1_1 ~~ theta_1_1 * y1_1`\
`#> y1_2 ~~ theta_1_1 * y1_2`\
`#> y1_3 ~~ theta_1_1 * y1_3`\
`#> y1_4 ~~ theta_1_1 * y1_4`\
`#> y1_5 ~~ theta_1_1 * y1_5`\
`#> y2_0 ~~ theta_2_2 * y2_0`\
`#> y2_1 ~~ theta_2_2 * y2_1`\
`#> y2_2 ~~ theta_2_2 * y2_2`\
`#> y2_3 ~~ theta_2_2 * y2_3`\
`#> y2_4 ~~ theta_2_2 * y2_4`\
`#> y2_5 ~~ theta_2_2 * y2_5`\
`#> y1_0 ~ 0 * 1`\
`#> y1_1 ~ 0 * 1`\
`#> y1_2 ~ 0 * 1`\
`#> y1_3 ~ 0 * 1`\
`#> y1_4 ~ 0 * 1`\
`#> y1_5 ~ 0 * 1`\
`#> y2_0 ~ 0 * 1`\
`#> y2_1 ~ 0 * 1`\
`#> y2_2 ~ 0 * 1`\
`#> y2_3 ~ 0 * 1`\
`#> y2_4 ~ 0 * 1`\
`#> y2_5 ~ 0 * 1`

[`lavaan::lavaan()`](https://rdrr.io/pkg/lavaan/man/lavaan.html) adds
nothing to the model by itself, so every parameter above is exactly the
one written.

\
`fit_lavaan`` ``<-`` ``lavaan``::`[`lavaan`](https://rdrr.io/pkg/lavaan/man/lavaan.html)`(`\
`  model ``=`` ``model``,`\
`  data ``=`` ``data_wide`\
`)`\
`lavaan``::``summary``(``fit_lavaan``)`\
`#> lavaan 0.7-4 ended normally after 46 iterations`\
`#> `\
`#>   Estimator                                         ML`\
`#>   Optimization method                           NLMINB`\
`#>   Number of model parameters                        46`\
`#>   Number of equality constraints                    26`\
`#> `\
`#>   Number of observations                           500`\
`#> `\
`#> Model Test User Model:`\
`#>                                                       `\
`#>   Test statistic                                56.853`\
`#>   Degrees of freedom                                70`\
`#>   P-value (Chi-square)                           0.871`\
`#>                                                       `\
`#>   Browne's residual (NT model-based) test             `\
`#>   Test statistic                                57.498`\
`#>   Degrees of freedom                                70`\
`#>   P-value (Chi-square)                           0.858`\
`#> `\
`#> Parameter Estimates:`\
`#> `\
`#>   Standard errors                             Standard`\
`#>   Information                                 Expected`\
`#>   Information saturated (h1) model          Structured`\
`#> `\
`#> Latent Variables:`\
`#>                    Estimate  Std.Err  z-value  P(>|z|)`\
`#>   l1_0 =~                                             `\
`#>     y1_0              1.000                           `\
`#>   l1_1 =~                                             `\
`#>     y1_1              1.000                           `\
`#>   l1_2 =~                                             `\
`#>     y1_2              1.000                           `\
`#>   l1_3 =~                                             `\
`#>     y1_3              1.000                           `\
`#>   l1_4 =~                                             `\
`#>     y1_4              1.000                           `\
`#>   l1_5 =~                                             `\
`#>     y1_5              1.000                           `\
`#>   l2_0 =~                                             `\
`#>     y2_0              1.000                           `\
`#>   l2_1 =~                                             `\
`#>     y2_1              1.000                           `\
`#>   l2_2 =~                                             `\
`#>     y2_2              1.000                           `\
`#>   l2_3 =~                                             `\
`#>     y2_3              1.000                           `\
`#>   l2_4 =~                                             `\
`#>     y2_4              1.000                           `\
`#>   l2_5 =~                                             `\
`#>     y2_5              1.000                           `\
`#>   d1_1 =~                                             `\
`#>     l1_1              1.000                           `\
`#>   d1_2 =~                                             `\
`#>     l1_2              1.000                           `\
`#>   d1_3 =~                                             `\
`#>     l1_3              1.000                           `\
`#>   d1_4 =~                                             `\
`#>     l1_4              1.000                           `\
`#>   d1_5 =~                                             `\
`#>     l1_5              1.000                           `\
`#>   d2_1 =~                                             `\
`#>     l2_1              1.000                           `\
`#>   d2_2 =~                                             `\
`#>     l2_2              1.000                           `\
`#>   d2_3 =~                                             `\
`#>     l2_3              1.000                           `\
`#>   d2_4 =~                                             `\
`#>     l2_4              1.000                           `\
`#>   d2_5 =~                                             `\
`#>     l2_5              1.000                           `\
`#>   s1 =~                                               `\
`#>     d1_1              1.000                           `\
`#>     d1_2              1.000                           `\
`#>     d1_3              1.000                           `\
`#>     d1_4              1.000                           `\
`#>     d1_5              1.000                           `\
`#>   s2 =~                                               `\
`#>     d2_1              1.000                           `\
`#>     d2_2              1.000                           `\
`#>     d2_3              1.000                           `\
`#>     d2_4              1.000                           `\
`#>     d2_5              1.000                           `\
`#> `\
`#> Regressions:`\
`#>                    Estimate  Std.Err  z-value  P(>|z|)`\
`#>   l1_1 ~                                              `\
`#>     l1_0              1.000                           `\
`#>   l1_2 ~                                              `\
`#>     l1_1              1.000                           `\
`#>   l1_3 ~                                              `\
`#>     l1_2              1.000                           `\
`#>   l1_4 ~                                              `\
`#>     l1_3              1.000                           `\
`#>   l1_5 ~                                              `\
`#>     l1_4              1.000                           `\
`#>   l2_1 ~                                              `\
`#>     l2_0              1.000                           `\
`#>   l2_2 ~                                              `\
`#>     l2_1              1.000                           `\
`#>   l2_3 ~                                              `\
`#>     l2_2              1.000                           `\
`#>   l2_4 ~                                              `\
`#>     l2_3              1.000                           `\
`#>   l2_5 ~                                              `\
`#>     l2_4              1.000                           `\
`#>   d1_1 ~                                              `\
`#>     l1_0     (b_1)   -0.218    0.019  -11.380    0.000`\
`#>     l2_0    (g_1_)    0.112    0.016    7.080    0.000`\
`#>   d1_2 ~                                              `\
`#>     l1_1     (b_1)   -0.218    0.019  -11.380    0.000`\
`#>     l2_1    (g_1_)    0.112    0.016    7.080    0.000`\
`#>   d1_3 ~                                              `\
`#>     l1_2     (b_1)   -0.218    0.019  -11.380    0.000`\
`#>     l2_2    (g_1_)    0.112    0.016    7.080    0.000`\
`#>   d1_4 ~                                              `\
`#>     l1_3     (b_1)   -0.218    0.019  -11.380    0.000`\
`#>     l2_3    (g_1_)    0.112    0.016    7.080    0.000`\
`#>   d1_5 ~                                              `\
`#>     l1_4     (b_1)   -0.218    0.019  -11.380    0.000`\
`#>     l2_4    (g_1_)    0.112    0.016    7.080    0.000`\
`#>   d2_1 ~                                              `\
`#>     l2_0     (b_2)   -0.305    0.016  -19.027    0.000`\
`#>     l1_0    (g_2_)    0.204    0.020   10.439    0.000`\
`#>   d2_2 ~                                              `\
`#>     l2_1     (b_2)   -0.305    0.016  -19.027    0.000`\
`#>     l1_1    (g_2_)    0.204    0.020   10.439    0.000`\
`#>   d2_3 ~                                              `\
`#>     l2_2     (b_2)   -0.305    0.016  -19.027    0.000`\
`#>     l1_2    (g_2_)    0.204    0.020   10.439    0.000`\
`#>   d2_4 ~                                              `\
`#>     l2_3     (b_2)   -0.305    0.016  -19.027    0.000`\
`#>     l1_3    (g_2_)    0.204    0.020   10.439    0.000`\
`#>   d2_5 ~                                              `\
`#>     l2_4     (b_2)   -0.305    0.016  -19.027    0.000`\
`#>     l1_4    (g_2_)    0.204    0.020   10.439    0.000`\
`#> `\
`#> Covariances:`\
`#>                    Estimate  Std.Err  z-value  P(>|z|)`\
`#>   l1_0 ~~                                             `\
`#>     l2_0    (s0_2)    0.265    0.053    4.957    0.000`\
`#>     s1    (s0_3_1)    0.152    0.028    5.518    0.000`\
`#>     s2    (s0_4_1)    0.030    0.030    1.014    0.311`\
`#>   l2_0 ~~                                             `\
`#>     s1    (s0_3_2)    0.039    0.028    1.376    0.169`\
`#>     s2    (s0_4_2)    0.174    0.028    6.159    0.000`\
`#>   s1 ~~                                               `\
`#>     s2    (s0_4_3)    0.030    0.017    1.793    0.073`\
`#> `\
`#> Intercepts:`\
`#>                    Estimate  Std.Err  z-value  P(>|z|)`\
`#>     l1_0    (m0_1)    1.990    0.048   41.187    0.000`\
`#>     l2_0    (m0_2)    0.935    0.049   18.994    0.000`\
`#>     s1      (m0_3)    0.519    0.042   12.497    0.000`\
`#>     s2      (m0_4)    0.380    0.042    8.966    0.000`\
`#>    .y1_0              0.000                           `\
`#>    .y1_1              0.000                           `\
`#>    .y1_2              0.000                           `\
`#>    .y1_3              0.000                           `\
`#>    .y1_4              0.000                           `\
`#>    .y1_5              0.000                           `\
`#>    .y2_0              0.000                           `\
`#>    .y2_1              0.000                           `\
`#>    .y2_2              0.000                           `\
`#>    .y2_3              0.000                           `\
`#>    .y2_4              0.000                           `\
`#>    .y2_5              0.000                           `\
`#> `\
`#> Variances:`\
`#>                    Estimate  Std.Err  z-value  P(>|z|)`\
`#>    .l1_1              0.000                           `\
`#>    .l1_2              0.000                           `\
`#>    .l1_3              0.000                           `\
`#>    .l1_4              0.000                           `\
`#>    .l1_5              0.000                           `\
`#>    .l2_1              0.000                           `\
`#>    .l2_2              0.000                           `\
`#>    .l2_3              0.000                           `\
`#>    .l2_4              0.000                           `\
`#>    .l2_5              0.000                           `\
`#>    .d1_1              0.000                           `\
`#>    .d1_2              0.000                           `\
`#>    .d1_3              0.000                           `\
`#>    .d1_4              0.000                           `\
`#>    .d1_5              0.000                           `\
`#>    .d2_1              0.000                           `\
`#>    .d2_2              0.000                           `\
`#>    .d2_3              0.000                           `\
`#>    .d2_4              0.000                           `\
`#>    .d2_5              0.000                           `\
`#>     l1_0    (s0_1)    1.018    0.073   14.034    0.000`\
`#>     l2_0    (s0_2)    1.046    0.076   13.828    0.000`\
`#>     s1      (s0_3)    0.260    0.025   10.585    0.000`\
`#>     s2      (s0_4)    0.270    0.023   11.855    0.000`\
`#>    .y1_0    (t_1_)    0.193    0.006   31.564    0.000`\
`#>    .y1_1    (t_1_)    0.193    0.006   31.564    0.000`\
`#>    .y1_2    (t_1_)    0.193    0.006   31.564    0.000`\
`#>    .y1_3    (t_1_)    0.193    0.006   31.564    0.000`\
`#>    .y1_4    (t_1_)    0.193    0.006   31.564    0.000`\
`#>    .y1_5    (t_1_)    0.193    0.006   31.564    0.000`\
`#>    .y2_0    (t_2_)    0.204    0.007   31.402    0.000`\
`#>    .y2_1    (t_2_)    0.204    0.007   31.402    0.000`\
`#>    .y2_2    (t_2_)    0.204    0.007   31.402    0.000`\
`#>    .y2_3    (t_2_)    0.204    0.007   31.402    0.000`\
`#>    .y2_4    (t_2_)    0.204    0.007   31.402    0.000`\
`#>    .y2_5    (t_2_)    0.204    0.007   31.402    0.000`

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
population values. The variances and covariances of the initial true
levels and the slopes are one block of `S`: the label matrix and
\boldsymbol{\Sigma}\_{0}.

\
`waves`` ``<-`` ``0``:``(``time`` ``-`` ``1``)`\
`y1`` ``<-`` `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"y1_"``, ``waves``)`\
`y2`` ``<-`` `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"y2_"``, ``waves``)`\
`l1`` ``<-`` `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"l1_"``, ``waves``)`\
`l2`` ``<-`` `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"l2_"``, ``waves``)`\
`d1`` ``<-`` `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"d1_"``, ``waves``[``-``1``]``)`\
`d2`` ``<-`` `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"d2_"``, ``waves``[``-``1``]``)`\
`initial`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"l1_0"``, ``"l2_0"``, ``"s1"``, ``"s2"``)`\
`manifest`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``y1``, ``y2``)`\
`latent`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``l1``, ``l2``, ``d1``, ``d2``, ``"s1"``, ``"s2"``)`\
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
`# true levels`\
`a_values``[`[`cbind`](https://rdrr.io/r/base/cbind.html)`(``y1``, ``l1``)``]`` ``<-`` ``1`\
`a_values``[`[`cbind`](https://rdrr.io/r/base/cbind.html)`(``y2``, ``l2``)``]`` ``<-`` ``1`\
`# each true level is the previous level plus the change`\
`a_values``[`[`cbind`](https://rdrr.io/r/base/cbind.html)`(``l1``[``-``1``]``, ``l1``[``-``time``]``)``]`` ``<-`` ``1`\
`a_values``[`[`cbind`](https://rdrr.io/r/base/cbind.html)`(``l2``[``-``1``]``, ``l2``[``-``time``]``)``]`` ``<-`` ``1`\
`a_values``[`[`cbind`](https://rdrr.io/r/base/cbind.html)`(``l1``[``-``1``]``, ``d1``)``]`` ``<-`` ``1`\
`a_values``[`[`cbind`](https://rdrr.io/r/base/cbind.html)`(``l2``[``-``1``]``, ``d2``)``]`` ``<-`` ``1`\
`# the change: self-feedback and coupling`\
`a_labels``[`[`cbind`](https://rdrr.io/r/base/cbind.html)`(``d1``, ``l1``[``-``time``]``)``]`` ``<-`` ``"b_1"`\
`a_values``[`[`cbind`](https://rdrr.io/r/base/cbind.html)`(``d1``, ``l1``[``-``time``]``)``]`` ``<-`` ``b_1`\
`a_labels``[`[`cbind`](https://rdrr.io/r/base/cbind.html)`(``d1``, ``l2``[``-``time``]``)``]`` ``<-`` ``"g_1_2"`\
`a_values``[`[`cbind`](https://rdrr.io/r/base/cbind.html)`(``d1``, ``l2``[``-``time``]``)``]`` ``<-`` ``g_1_2`\
`a_labels``[`[`cbind`](https://rdrr.io/r/base/cbind.html)`(``d2``, ``l2``[``-``time``]``)``]`` ``<-`` ``"b_2"`\
`a_values``[`[`cbind`](https://rdrr.io/r/base/cbind.html)`(``d2``, ``l2``[``-``time``]``)``]`` ``<-`` ``b_2`\
`a_labels``[`[`cbind`](https://rdrr.io/r/base/cbind.html)`(``d2``, ``l1``[``-``time``]``)``]`` ``<-`` ``"g_2_1"`\
`a_values``[`[`cbind`](https://rdrr.io/r/base/cbind.html)`(``d2``, ``l1``[``-``time``]``)``]`` ``<-`` ``g_2_1`\
`# the change: slopes`\
`a_values``[``d1``, ``"s1"``]`` ``<-`` ``1`\
`a_values``[``d2``, ``"s2"``]`` ``<-`` ``1`\
`# initial true levels and slopes: means`\
`m_labels``[``1``, ``initial``]`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"mu0_1_1"``, ``"mu0_2_1"``, ``"mu0_3_1"``, ``"mu0_4_1"``)`\
`m_values``[``1``, ``initial``]`` ``<-`` ``mu0`\
`# initial true levels and slopes: variances and covariances`\
`s_labels``[``initial``, ``initial``]`` ``<-`` ``labels_sigma0`\
`s_values``[``initial``, ``initial``]`` ``<-`` ``sigma0`\
`# measurement error variances, equal over time`\
`s_labels``[`[`cbind`](https://rdrr.io/r/base/cbind.html)`(``y1``, ``y1``)``]`` ``<-`` ``"theta_1_1"`\
`s_values``[`[`cbind`](https://rdrr.io/r/base/cbind.html)`(``y1``, ``y1``)``]`` ``<-`` ``theta``[``1``, ``1``]`\
`s_labels``[`[`cbind`](https://rdrr.io/r/base/cbind.html)`(``y2``, ``y2``)``]`` ``<-`` ``"theta_2_2"`\
`s_values``[`[`cbind`](https://rdrr.io/r/base/cbind.html)`(``y2``, ``y2``)``]`` ``<-`` ``theta``[``2``, ``2``]`\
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
`  name ``=`` ``"lcs_sem"``,`\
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
`#> Summary of lcs_sem `\
`#>  `\
`#> free parameters:`\
`#>          name matrix  row  col    Estimate   Std.Error A`\
`#> 1         b_1      A d1_1 l1_0 -0.21816800 0.019351445  `\
`#> 2       g_2_1      A d2_1 l1_0  0.20377913 0.019600679  `\
`#> 3       g_1_2      A d1_1 l2_0  0.11174587 0.015889583  `\
`#> 4         b_2      A d2_1 l2_0 -0.30545579 0.016205094  `\
`#> 5   theta_1_1      S y1_0 y1_0  0.19326285 0.006127624  `\
`#> 6   theta_2_2      S y2_0 y2_0  0.20416507 0.006497742  `\
`#> 7  sigma0_1_1      S l1_0 l1_0  1.01826798 0.072531292  `\
`#> 8  sigma0_2_1      S l1_0 l2_0  0.26473318 0.053392434  `\
`#> 9  sigma0_2_2      S l2_0 l2_0  1.04642492 0.075629989  `\
`#> 10 sigma0_3_1      S l1_0   s1  0.15205683 0.027600614  `\
`#> 11 sigma0_3_2      S l2_0   s1  0.03864752 0.028036381  `\
`#> 12 sigma0_3_3      S   s1   s1  0.25952649 0.024631397  `\
`#> 13 sigma0_4_1      S l1_0   s2  0.03014070 0.029663757  `\
`#> 14 sigma0_4_2      S l2_0   s2  0.17376617 0.028223638  `\
`#> 15 sigma0_4_3      S   s1   s2  0.03000676 0.016852101  `\
`#> 16 sigma0_4_4      S   s2   s2  0.27040859 0.022911997  `\
`#> 17    mu0_1_1      M    1 l1_0  1.99043368 0.048324347  `\
`#> 18    mu0_2_1      M    1 l2_0  0.93548673 0.049257585  `\
`#> 19    mu0_3_1      M    1   s1  0.51864688 0.041610424  `\
`#> 20    mu0_4_1      M    1   s2  0.37968306 0.042310077  `\
`#> `\
`#> Model Statistics: `\
`#>                |  Parameters  |  Degrees of Freedom  |  Fit (-2lnL units)`\
`#>        Model:             20                   5980              12997.75`\
`#>    Saturated:             90                   5910                    NA`\
`#> Independence:             24                   5976                    NA`\
`#> Number of observations/statistics: 500/6000`\
`#> `\
`#> Information Criteria: `\
`#>       |  df Penalty  |  Parameters Penalty  |  Sample-Size Adjusted`\
`#> AIC:        1037.75               13037.75                 13039.50`\
`#> BIC:      -24165.61               13122.04                 13058.56`\
`#> To get additional fit indices, see help(mxRefModels)`\
`#> timestamp: 2026-12-14 00:09:02 `\
`#> Wall clock time: 0.07158327 secs `\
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
`  b_1 ``=`` ``b_1``,`\
`  b_2 ``=`` ``b_2``,`\
`  g_1_2 ``=`` ``g_1_2``,`\
`  g_2_1 ``=`` ``g_2_1``,`\
`  theta_1_1 ``=`` ``theta``[``1``, ``1``]``,`\
`  theta_2_2 ``=`` ``theta``[``2``, ``2``]`\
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

| Parameter  | Population | Estimate |    SE |   Bias |   2.5% |  97.5% | Covers |
|:-----------|-----------:|---------:|------:|-------:|-------:|-------:|:-------|
| mu0_1_1    |       2.00 |    1.990 | 0.048 | -0.010 |  1.896 |  2.085 | TRUE   |
| mu0_2_1    |       1.00 |    0.935 | 0.049 | -0.065 |  0.839 |  1.032 | TRUE   |
| mu0_3_1    |       0.50 |    0.519 | 0.042 |  0.019 |  0.437 |  0.600 | TRUE   |
| mu0_4_1    |       0.40 |    0.380 | 0.042 | -0.020 |  0.297 |  0.463 | TRUE   |
| sigma0_1_1 |       1.00 |    1.018 | 0.073 |  0.018 |  0.876 |  1.160 | TRUE   |
| sigma0_2_1 |       0.30 |    0.265 | 0.053 | -0.035 |  0.160 |  0.369 | TRUE   |
| sigma0_3_1 |       0.15 |    0.152 | 0.028 |  0.002 |  0.098 |  0.206 | TRUE   |
| sigma0_4_1 |       0.05 |    0.030 | 0.030 | -0.020 | -0.028 |  0.088 | TRUE   |
| sigma0_2_2 |       1.00 |    1.046 | 0.076 |  0.046 |  0.898 |  1.194 | TRUE   |
| sigma0_3_2 |       0.05 |    0.039 | 0.028 | -0.011 | -0.016 |  0.094 | TRUE   |
| sigma0_4_2 |       0.15 |    0.174 | 0.028 |  0.024 |  0.118 |  0.229 | TRUE   |
| sigma0_3_3 |       0.25 |    0.260 | 0.025 |  0.010 |  0.211 |  0.308 | TRUE   |
| sigma0_4_3 |       0.05 |    0.030 | 0.017 | -0.020 | -0.003 |  0.063 | TRUE   |
| sigma0_4_4 |       0.25 |    0.270 | 0.023 |  0.020 |  0.226 |  0.315 | TRUE   |
| b_1        |      -0.20 |   -0.218 | 0.019 | -0.018 | -0.256 | -0.180 | TRUE   |
| b_2        |      -0.30 |   -0.305 | 0.016 | -0.005 | -0.337 | -0.274 | TRUE   |
| g_1_2      |       0.10 |    0.112 | 0.016 |  0.012 |  0.081 |  0.143 | TRUE   |
| g_2_1      |       0.20 |    0.204 | 0.020 |  0.004 |  0.165 |  0.242 | TRUE   |
| theta_1_1  |       0.20 |    0.193 | 0.006 | -0.007 |  0.181 |  0.205 | TRUE   |
| theta_2_2  |       0.20 |    0.204 | 0.006 |  0.004 |  0.191 |  0.217 | TRUE   |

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
| mu0_1_1    |       2.00 |    1.990 | 0.048 | -0.010 |  1.896 |  2.085 | TRUE   |
| mu0_2_1    |       1.00 |    0.935 | 0.049 | -0.065 |  0.839 |  1.032 | TRUE   |
| mu0_3_1    |       0.50 |    0.519 | 0.042 |  0.019 |  0.437 |  0.600 | TRUE   |
| mu0_4_1    |       0.40 |    0.380 | 0.042 | -0.020 |  0.297 |  0.463 | TRUE   |
| sigma0_1_1 |       1.00 |    1.018 | 0.073 |  0.018 |  0.876 |  1.160 | TRUE   |
| sigma0_2_1 |       0.30 |    0.265 | 0.053 | -0.035 |  0.160 |  0.369 | TRUE   |
| sigma0_3_1 |       0.15 |    0.152 | 0.028 |  0.002 |  0.098 |  0.206 | TRUE   |
| sigma0_4_1 |       0.05 |    0.030 | 0.030 | -0.020 | -0.028 |  0.088 | TRUE   |
| sigma0_2_2 |       1.00 |    1.046 | 0.076 |  0.046 |  0.898 |  1.195 | TRUE   |
| sigma0_3_2 |       0.05 |    0.039 | 0.028 | -0.011 | -0.016 |  0.094 | TRUE   |
| sigma0_4_2 |       0.15 |    0.174 | 0.028 |  0.024 |  0.118 |  0.229 | TRUE   |
| sigma0_3_3 |       0.25 |    0.260 | 0.025 |  0.010 |  0.211 |  0.308 | TRUE   |
| sigma0_4_3 |       0.05 |    0.030 | 0.017 | -0.020 | -0.003 |  0.063 | TRUE   |
| sigma0_4_4 |       0.25 |    0.270 | 0.023 |  0.020 |  0.226 |  0.315 | TRUE   |
| b_1        |      -0.20 |   -0.218 | 0.019 | -0.018 | -0.256 | -0.180 | TRUE   |
| b_2        |      -0.30 |   -0.305 | 0.016 | -0.005 | -0.337 | -0.274 | TRUE   |
| g_1_2      |       0.10 |    0.112 | 0.016 |  0.012 |  0.081 |  0.143 | TRUE   |
| g_2_1      |       0.20 |    0.204 | 0.020 |  0.004 |  0.165 |  0.242 | TRUE   |
| theta_1_1  |       0.20 |    0.193 | 0.006 | -0.007 |  0.181 |  0.205 | TRUE   |
| theta_2_2  |       0.20 |    0.204 | 0.006 |  0.004 |  0.191 |  0.217 | TRUE   |

Population values and OpenMx state space estimates (one simulated data
set) {.table style="width:99%;"}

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

| Parameter  | Population | Estimate |    SE |   Bias |   2.5% |  97.5% | Covers |
|:-----------|-----------:|---------:|------:|-------:|-------:|-------:|:-------|
| mu0_1_1    |       2.00 |    1.990 | 0.048 | -0.010 |  1.896 |  2.085 | TRUE   |
| mu0_2_1    |       1.00 |    0.935 | 0.049 | -0.065 |  0.839 |  1.032 | TRUE   |
| mu0_3_1    |       0.50 |    0.519 | 0.042 |  0.019 |  0.437 |  0.600 | TRUE   |
| mu0_4_1    |       0.40 |    0.380 | 0.042 | -0.020 |  0.297 |  0.463 | TRUE   |
| sigma0_1_1 |       1.00 |    1.018 | 0.073 |  0.018 |  0.876 |  1.160 | TRUE   |
| sigma0_2_1 |       0.30 |    0.265 | 0.053 | -0.035 |  0.160 |  0.369 | TRUE   |
| sigma0_3_1 |       0.15 |    0.152 | 0.028 |  0.002 |  0.098 |  0.206 | TRUE   |
| sigma0_4_1 |       0.05 |    0.030 | 0.030 | -0.020 | -0.028 |  0.088 | TRUE   |
| sigma0_2_2 |       1.00 |    1.046 | 0.076 |  0.046 |  0.898 |  1.195 | TRUE   |
| sigma0_3_2 |       0.05 |    0.039 | 0.028 | -0.011 | -0.016 |  0.094 | TRUE   |
| sigma0_4_2 |       0.15 |    0.174 | 0.028 |  0.024 |  0.118 |  0.229 | TRUE   |
| sigma0_3_3 |       0.25 |    0.260 | 0.025 |  0.010 |  0.211 |  0.308 | TRUE   |
| sigma0_4_3 |       0.05 |    0.030 | 0.017 | -0.020 | -0.003 |  0.063 | TRUE   |
| sigma0_4_4 |       0.25 |    0.270 | 0.023 |  0.020 |  0.226 |  0.315 | TRUE   |
| b_1        |      -0.20 |   -0.218 | 0.019 | -0.018 | -0.256 | -0.181 | TRUE   |
| b_2        |      -0.30 |   -0.305 | 0.016 | -0.005 | -0.337 | -0.274 | TRUE   |
| g_1_2      |       0.10 |    0.112 | 0.016 |  0.012 |  0.081 |  0.143 | TRUE   |
| g_2_1      |       0.20 |    0.204 | 0.020 |  0.004 |  0.166 |  0.242 | TRUE   |
| theta_1_1  |       0.20 |    0.193 | 0.006 | -0.007 |  0.181 |  0.205 | TRUE   |
| theta_2_2  |       0.20 |    0.204 | 0.007 |  0.004 |  0.191 |  0.217 | TRUE   |

Population values and lavaan estimates (one simulated data set) {.table
style="width:99%;"}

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

| Parameter  | Population | Estimate |    SE |   Bias |   2.5% |  97.5% | Covers |
|:-----------|-----------:|---------:|------:|-------:|-------:|-------:|:-------|
| mu0_1_1    |       2.00 |    1.990 | 0.048 | -0.010 |  1.896 |  2.085 | TRUE   |
| mu0_2_1    |       1.00 |    0.935 | 0.049 | -0.065 |  0.839 |  1.032 | TRUE   |
| mu0_3_1    |       0.50 |    0.519 | 0.042 |  0.019 |  0.437 |  0.600 | TRUE   |
| mu0_4_1    |       0.40 |    0.380 | 0.042 | -0.020 |  0.297 |  0.463 | TRUE   |
| sigma0_1_1 |       1.00 |    1.018 | 0.073 |  0.018 |  0.876 |  1.160 | TRUE   |
| sigma0_2_1 |       0.30 |    0.265 | 0.053 | -0.035 |  0.160 |  0.369 | TRUE   |
| sigma0_3_1 |       0.15 |    0.152 | 0.028 |  0.002 |  0.098 |  0.206 | TRUE   |
| sigma0_4_1 |       0.05 |    0.030 | 0.030 | -0.020 | -0.028 |  0.088 | TRUE   |
| sigma0_2_2 |       1.00 |    1.046 | 0.076 |  0.046 |  0.898 |  1.195 | TRUE   |
| sigma0_3_2 |       0.05 |    0.039 | 0.028 | -0.011 | -0.016 |  0.094 | TRUE   |
| sigma0_4_2 |       0.15 |    0.174 | 0.028 |  0.024 |  0.118 |  0.229 | TRUE   |
| sigma0_3_3 |       0.25 |    0.260 | 0.025 |  0.010 |  0.211 |  0.308 | TRUE   |
| sigma0_4_3 |       0.05 |    0.030 | 0.017 | -0.020 | -0.003 |  0.063 | TRUE   |
| sigma0_4_4 |       0.25 |    0.270 | 0.023 |  0.020 |  0.226 |  0.315 | TRUE   |
| b_1        |      -0.20 |   -0.218 | 0.019 | -0.018 | -0.256 | -0.180 | TRUE   |
| b_2        |      -0.30 |   -0.305 | 0.016 | -0.005 | -0.337 | -0.274 | TRUE   |
| g_1_2      |       0.10 |    0.112 | 0.016 |  0.012 |  0.081 |  0.143 | TRUE   |
| g_2_1      |       0.20 |    0.204 | 0.020 |  0.004 |  0.165 |  0.242 | TRUE   |
| theta_1_1  |       0.20 |    0.193 | 0.006 | -0.007 |  0.181 |  0.205 | TRUE   |
| theta_2_2  |       0.20 |    0.204 | 0.006 |  0.004 |  0.191 |  0.217 | TRUE   |

Population values and OpenMx SEM estimates (one simulated data set)
{.table style="width:99%;"}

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

| Parameter  | Population |   dynr | OpenMx (SSM) | lavaan | OpenMx (SEM) |
|:-----------|-----------:|-------:|-------------:|-------:|-------------:|
| mu0_1_1    |       2.00 |  1.990 |        1.990 |  1.990 |        1.990 |
| mu0_2_1    |       1.00 |  0.935 |        0.935 |  0.935 |        0.935 |
| mu0_3_1    |       0.50 |  0.519 |        0.519 |  0.519 |        0.519 |
| mu0_4_1    |       0.40 |  0.380 |        0.380 |  0.380 |        0.380 |
| sigma0_1_1 |       1.00 |  1.018 |        1.018 |  1.018 |        1.018 |
| sigma0_2_1 |       0.30 |  0.265 |        0.265 |  0.265 |        0.265 |
| sigma0_3_1 |       0.15 |  0.152 |        0.152 |  0.152 |        0.152 |
| sigma0_4_1 |       0.05 |  0.030 |        0.030 |  0.030 |        0.030 |
| sigma0_2_2 |       1.00 |  1.046 |        1.046 |  1.046 |        1.046 |
| sigma0_3_2 |       0.05 |  0.039 |        0.039 |  0.039 |        0.039 |
| sigma0_4_2 |       0.15 |  0.174 |        0.174 |  0.174 |        0.174 |
| sigma0_3_3 |       0.25 |  0.260 |        0.260 |  0.260 |        0.260 |
| sigma0_4_3 |       0.05 |  0.030 |        0.030 |  0.030 |        0.030 |
| sigma0_4_4 |       0.25 |  0.270 |        0.270 |  0.270 |        0.270 |
| b_1        |      -0.20 | -0.218 |       -0.218 | -0.218 |       -0.218 |
| b_2        |      -0.30 | -0.305 |       -0.305 | -0.305 |       -0.305 |
| g_1_2      |       0.10 |  0.112 |        0.112 |  0.112 |        0.112 |
| g_2_1      |       0.20 |  0.204 |        0.204 |  0.204 |        0.204 |
| theta_1_1  |       0.20 |  0.193 |        0.193 |  0.193 |        0.193 |
| theta_2_2  |       0.20 |  0.204 |        0.204 |  0.204 |        0.204 |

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

McArdle, J. J. (2009). Latent variable modeling of differences and
changes with longitudinal data. *Annual Review of Psychology*, *60*(1),
577–605. <https://doi.org/10.1146/annurev.psych.60.110707.163612>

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
