# Steady-State Mean Vector for the Latent Variables in the Linear Stochastic Differential Equation Model

Computes the steady-state mean vector for the latent variables in the
linear stochastic differential equation model.

## Usage

``` r
LinSDEMeanEta(phi, iota)
```

## Arguments

- phi:

  Numeric \\(q \times q\\) matrix. The drift matrix which represents the
  rate of change of the solution in the absence of any random
  fluctuations (\\(\boldsymbol{\Phi}\\)).

- iota:

  Numeric vector of length \\(q\\). An unobserved term that is constant
  over time (\\(\boldsymbol{\iota}\\)).

## Value

Returns a numeric vector.

## Details

The steady-state mean vector for the latent variables in the linear
stochastic differential equation model \\(\mathrm{Mean} \left(
\boldsymbol{\eta} \right)\\) is given by \$\$ \mathrm{Mean} \left(
\boldsymbol{\eta} \right) = -\boldsymbol{\Phi}^{-1} \boldsymbol{\iota}
\$\$ where \\(\boldsymbol{\Phi}\\) is the drift matrix, and
\\(\boldsymbol{\iota}\\) is an unobserved term that is constant over
time.

The steady state exists only when the system is stable: the real parts
of all eigenvalues of \\(\boldsymbol{\Phi}\\) are negative. The function
stops when it is not.

## References

Chow, S.-M., Ho, M. R., Hamaker, E. L., & Dolan, C. V. (2010).
Equivalence and differences between structural equation modeling and
state-space modeling techniques. *Structural Equation Modeling: A
Multidisciplinary Journal*, 17(2), 303-332.
[doi:10.1080/10705511003661553](https://doi.org/10.1080/10705511003661553)

Chow, S.-M., Losardo, D., Park, J., & Molenaar, P. C. M. (2023).
Continuous-time dynamic models: Connections to structural equation
models and other discrete-time models. In R. H. Hoyle (Ed.), Handbook of
structural equation modeling (2nd ed.). The Guilford Press.

Harvey, A. C. (1990). Forecasting, structural time series models and the
Kalman filter. Cambridge University Press.
[doi:10.1017/cbo9781107049994](https://doi.org/10.1017/cbo9781107049994)

## See also

Other Linear Stochastic Differential Equation Model Functions:
[`ExpMat()`](https://jeksterslab.github.io/simStateSpace/reference/ExpMat.md),
[`LinSDECovDeltaT()`](https://jeksterslab.github.io/simStateSpace/reference/LinSDECovDeltaT.md),
[`LinSDECovEta()`](https://jeksterslab.github.io/simStateSpace/reference/LinSDECovEta.md),
[`LinSDECovY()`](https://jeksterslab.github.io/simStateSpace/reference/LinSDECovY.md),
[`LinSDEInterceptEta()`](https://jeksterslab.github.io/simStateSpace/reference/LinSDEInterceptEta.md),
[`LinSDEInterceptY()`](https://jeksterslab.github.io/simStateSpace/reference/LinSDEInterceptY.md),
[`LinSDEMeanY()`](https://jeksterslab.github.io/simStateSpace/reference/LinSDEMeanY.md),
[`LogMat()`](https://jeksterslab.github.io/simStateSpace/reference/LogMat.md),
[`ProjectToHurwitz()`](https://jeksterslab.github.io/simStateSpace/reference/ProjectToHurwitz.md),
[`SimPhiN()`](https://jeksterslab.github.io/simStateSpace/reference/SimPhiN.md),
[`SimPhiN2()`](https://jeksterslab.github.io/simStateSpace/reference/SimPhiN2.md),
[`SimPhiNCovariate()`](https://jeksterslab.github.io/simStateSpace/reference/SimPhiNCovariate.md),
[`SimSSMLinSDEFixed()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMLinSDEFixed.md),
[`SimSSMLinSDEIVary()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMLinSDEIVary.md)

## Author

Ivan Jacob Agaloos Pesigan

## Examples

``` r
phi <- matrix(
  data = c(
    -0.357, 0.771, -0.450,
    0.0, -0.511, 0.729,
    0.0, 0.0, -0.693
  ),
  nrow = 3
)
iota <- rep(x = 1, times = 3)
LinSDEMeanEta(
  phi = phi,
  iota = iota
)
#> [1] 2.801120 6.183295 6.128597
```
