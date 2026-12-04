# Irregular Intervals, Missingness, and Measurement Bursts

## Overview

Intensive longitudinal studies rarely measure everyone at the same,
equally spaced occasions. Ecological momentary assessment (EMA) prompts
arrive at random times within the waking hours, the intervals differ
between persons, occasions are missed, persons drop out, and data often
come in measurement bursts: a week of prompts, several weeks without,
and another week.

This vignette shows how to simulate such designs:

- **continuous-time models**
  ([`SimSSMOUFixed()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMOUFixed.md),
  [`SimSSMOUIVary()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMOUIVary.md),
  [`SimSSMLinSDEFixed()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMLinSDEFixed.md),
  [`SimSSMLinSDEIVary()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMLinSDEIVary.md))
  take irregular and person-specific intervals in `delta_t`, and each
  interval is discretized exactly;
- **schedules**
  ([`ScheduleRandom()`](https://jeksterslab.github.io/simStateSpace/reference/ScheduleRandom.md),
  [`ScheduleExp()`](https://jeksterslab.github.io/simStateSpace/reference/ScheduleExp.md),
  [`ScheduleBurst()`](https://jeksterslab.github.io/simStateSpace/reference/ScheduleBurst.md))
  generate the observation times;
- **missingness**
  ([`SimMissing()`](https://jeksterslab.github.io/simStateSpace/reference/SimMissing.md))
  removes or masks observed values of any simulated data set: a schedule
  on a grid, dropout, missing at random, and missing completely at
  random. The latent states stay complete, as the truth.

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`simStateSpace`](https://github.com/jeksterslab/simStateSpace)`)`

## A Measurement-Burst Design in Continuous Time

Two bursts of five days, four prompts a day between 9:00 and 21:00, and
three weeks between the bursts. Time is in hours.

\
[`set.seed`](https://rdrr.io/r/base/Random.html)`(``42``)`\
`n`` ``<-`` ``5`\
`schedule`` ``<-`` `[`ScheduleBurst`](https://jeksterslab.github.io/simStateSpace/reference/ScheduleBurst.md)`(`\
`  n ``=`` ``n``,`\
`  bursts ``=`` ``2``,`\
`  days ``=`` ``5``,`\
`  beeps ``=`` ``4``,`\
`  gap ``=`` ``21``,`\
`  window ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``9``, ``21``)``,`\
`  day_length ``=`` ``24`\
`)`\
[`round`](https://rdrr.io/r/base/Round.html)`(``x ``=`` `[`head`](https://rdrr.io/r/utils/head.html)`(``x ``=`` ``schedule``[[``1``]``]``, n ``=`` ``8``)``, digits ``=`` ``2``)`\
`#> [1]  0.00  3.07  4.11  8.75 23.18 25.81 29.47 30.66`\
`delta_t`` ``<-`` `[`attr`](https://rdrr.io/r/base/attr.html)`(``x ``=`` ``schedule``, which ``=`` ``"delta_t"``)`\
`time`` ``<-`` `[`length`](https://rdrr.io/r/base/length.html)`(``x ``=`` ``schedule``[[``1``]``]``)`

A bivariate Ornstein-Uhlenbeck model, with the drift in hours (a
half-life of the autoregressive effects of about a day):

\
`p`` ``<-`` ``2`\
`mu`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``0``, ``0``)`\
`phi`` ``<-`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(`\
`  data ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``-``0.03``, ``0.01``, ``0.005``, ``-``0.025``)``,`\
`  nrow ``=`` ``p`\
`)`\
`sigma_l`` ``<-`` `[`t`](https://rdrr.io/r/base/t.html)`(``x ``=`` `[`chol`](https://rdrr.io/r/base/chol.html)`(``x ``=`` ``0.05`` ``*`` `[`diag`](https://rdrr.io/r/base/diag.html)`(``x ``=`` ``p``)``)``)`\
`sim`` ``<-`` `[`SimSSMOUFixed`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMOUFixed.md)`(`\
`  n ``=`` ``n``,`\
`  time ``=`` ``time``,`\
`  delta_t ``=`` ``delta_t``,`\
`  mu0 ``=`` ``mu``,`\
`  sigma0_l ``=`` `[`diag`](https://rdrr.io/r/base/diag.html)`(``x ``=`` ``p``)``,`\
`  mu ``=`` ``mu``,`\
`  phi ``=`` ``phi``,`\
`  sigma_l ``=`` ``sigma_l``,`\
`  nu ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0``, ``0``)``,`\
`  lambda ``=`` `[`diag`](https://rdrr.io/r/base/diag.html)`(``x ``=`` ``p``)``,`\
`  theta_l ``=`` `[`t`](https://rdrr.io/r/base/t.html)`(``x ``=`` `[`chol`](https://rdrr.io/r/base/chol.html)`(``x ``=`` ``0.2`` ``*`` `[`diag`](https://rdrr.io/r/base/diag.html)`(``x ``=`` ``p``)``)``)`\
`)`\
[`head`](https://rdrr.io/r/utils/head.html)`(``x ``=`` `[`as.data.frame`](https://rdrr.io/r/base/as.data.frame.html)`(``x ``=`` ``sim``)``)`\
`#>   id      time         y1          y2`\
`#> 1  1  0.000000 1.53230799 -0.03817147`\
`#> 2  1  3.066808 0.71395725 -0.02272232`\
`#> 3  1  4.114000 0.53286622  0.72732361`\
`#> 4  1  8.746925 0.07430985  0.15534051`\
`#> 5  1 23.180818 0.79842884 -1.11130792`\
`#> 6  1 25.812870 0.68019223 -1.63483965`

Each person has their own prompt times, so the data are in long format.

\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``sim``, id ``=`` ``1``:``2``)`

![](fig-vignettes-design-plot-ou-1.png)![](fig-vignettes-design-plot-ou-2.png)

## Missed Prompts and Dropout

[`SimMissing()`](https://jeksterslab.github.io/simStateSpace/reference/SimMissing.md)
masks the observed values. Here a prompt is missed with probability 0.2,
and a person leaves the study at each prompt with probability 0.005.

\
`miss`` ``<-`` `[`SimMissing`](https://jeksterslab.github.io/simStateSpace/reference/SimMissing.md)`(`\
`  x ``=`` ``sim``,`\
`  prob ``=`` ``0.2``,`\
`  dropout ``=`` ``0.005``,`\
`  occasion ``=`` ``TRUE`\
`)`\
`miss``$``missing``$``rate`\
`#> [1] 0.215`\
[`head`](https://rdrr.io/r/utils/head.html)`(``x ``=`` `[`as.data.frame`](https://rdrr.io/r/base/as.data.frame.html)`(``x ``=`` ``miss``)``)`\
`#>   id      time         y1          y2`\
`#> 1  1  0.000000 1.53230799 -0.03817147`\
`#> 2  1  3.066808 0.71395725 -0.02272232`\
`#> 3  1  4.114000 0.53286622  0.72732361`\
`#> 4  1  8.746925 0.07430985  0.15534051`\
`#> 5  1 23.180818 0.79842884 -1.11130792`\
`#> 6  1 25.812870         NA          NA`

Missing at random, given the previous observed values: the higher the
first variable at the last prompt, the more likely the next prompt is
missed.

\
`miss`` ``<-`` `[`SimMissing`](https://jeksterslab.github.io/simStateSpace/reference/SimMissing.md)`(`\
`  x ``=`` ``sim``,`\
`  mar ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(``a ``=`` ``-``1.5``, b ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``1``, ``0``)``)``,`\
`  occasion ``=`` ``TRUE`\
`)`\
`miss``$``missing``$``rate`\
`#> [1] 0.2`

## Other Irregular Schedules

A jittered grid (stratified random prompts around a regular grid) and
exponential intervals (a Poisson process):

\
`jittered`` ``<-`` `[`ScheduleRandom`](https://jeksterslab.github.io/simStateSpace/reference/ScheduleRandom.md)`(``n ``=`` ``n``, time ``=`` ``50``, delta_t ``=`` ``1``, jitter ``=`` ``0.4``)`\
`poisson`` ``<-`` `[`ScheduleExp`](https://jeksterslab.github.io/simStateSpace/reference/ScheduleExp.md)`(``n ``=`` ``n``, time ``=`` ``50``, rate ``=`` ``1``)`\
[`summary`](https://rdrr.io/r/base/summary.html)`(``object ``=`` `[`attr`](https://rdrr.io/r/base/attr.html)`(``x ``=`` ``poisson``, which ``=`` ``"delta_t"``)``[[``1``]``]``)`\
`#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. `\
`#> 0.00386 0.41658 0.70771 1.09174 1.51386 5.21590`

Both give `delta_t` for the continuous-time simulators in the same way
as
[`ScheduleBurst()`](https://jeksterslab.github.io/simStateSpace/reference/ScheduleBurst.md).

## Discrete-Time Models on a Grid

In a discrete-time model, the interval is fixed by the model. A burst
design is then the model on a fine grid with only the measured occasions
kept. With `grid = 0.5` (half-hours),
[`ScheduleBurst()`](https://jeksterslab.github.io/simStateSpace/reference/ScheduleBurst.md)
draws each prompt from the grid points of its block and returns the grid
occasions measured.

\
`schedule`` ``<-`` `[`ScheduleBurst`](https://jeksterslab.github.io/simStateSpace/reference/ScheduleBurst.md)`(`\
`  n ``=`` ``n``,`\
`  bursts ``=`` ``2``,`\
`  days ``=`` ``5``,`\
`  beeps ``=`` ``4``,`\
`  gap ``=`` ``21``,`\
`  window ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``9``, ``21``)``,`\
`  day_length ``=`` ``24``,`\
`  grid ``=`` ``0.5`\
`)`\
`index`` ``<-`` `[`attr`](https://rdrr.io/r/base/attr.html)`(``x ``=`` ``schedule``, which ``=`` ``"index"``)`\
`sim`` ``<-`` `[`SimSSMVARFixed`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMVARFixed.md)`(`\
`  n ``=`` ``n``,`\
`  time ``=`` `[`max`](https://rdrr.io/r/base/Extremes.html)`(`[`unlist`](https://rdrr.io/r/base/unlist.html)`(``x ``=`` ``index``)``)``,`\
`  mu0 ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0``, ``0``)``,`\
`  sigma0_l ``=`` `[`diag`](https://rdrr.io/r/base/diag.html)`(``x ``=`` ``2``)``,`\
`  alpha ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0``, ``0``)``,`\
`  beta ``=`` ``0.985`` ``*`` `[`diag`](https://rdrr.io/r/base/diag.html)`(``x ``=`` ``2``)``,`\
`  psi_l ``=`` `[`t`](https://rdrr.io/r/base/t.html)`(``x ``=`` `[`chol`](https://rdrr.io/r/base/chol.html)`(``x ``=`` ``0.06`` ``*`` `[`diag`](https://rdrr.io/r/base/diag.html)`(``x ``=`` ``2``)``)``)`\
`)`\
`miss`` ``<-`` `[`SimMissing`](https://jeksterslab.github.io/simStateSpace/reference/SimMissing.md)`(``x ``=`` ``sim``, keep ``=`` ``index``)`\
[`head`](https://rdrr.io/r/utils/head.html)`(``x ``=`` `[`as.data.frame`](https://rdrr.io/r/base/as.data.frame.html)`(``x ``=`` ``miss``)``)`\
`#>   id time         y1         y2`\
`#> 1  1    0 -1.2499678 -1.1009078`\
`#> 2  1    8 -0.8350961 -0.8874278`\
`#> 3  1   13 -0.7469288 -0.9888536`\
`#> 4  1   21 -0.4403354 -0.6504048`\
`#> 5  1   52  0.1726893 -1.0540763`\
`#> 6  1   54  0.5381483 -0.5068427`

## References

Chow, S.-M., Losardo, D., Park, J. J., & Molenaar, P. C. M. (2023).
Continuous-time dynamic models: Connections to structural equation
models and other discrete-time models. In R. H. Hoyle (Ed.), *Handbook
of structural equation modeling* (2nd ed.). The Guilford Press.

Pesigan, I. J. A., Russell, M. A., & Chow, S.-M. (2025). Inferences and
effect sizes for direct, indirect, and total effects in continuous-time
mediation models. *Psychological Methods*.
<https://doi.org/10.1037/met0000779>

R Core Team. (2026). *R: A language and environment for statistical
computing*. R Foundation for Statistical Computing.
<https://www.R-project.org/>
