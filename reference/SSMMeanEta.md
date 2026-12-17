# Steady-State Mean Vector for the Latent Variables in the State Space Model

Computes the steady-state mean vector for the latent variables in the
state space model.

## Usage

``` r
SSMMeanEta(beta, alpha)
```

## Arguments

- beta:

  Numeric matrix. Transition matrix relating the values of the latent
  variables at the previous to the current time point
  (\\(\boldsymbol{\beta}\\)).

- alpha:

  Numeric vector. Vector of constant values for the dynamic model
  (\\(\boldsymbol{\alpha}\\)).

## Value

Returns a numeric vector.

## Details

The steady-state mean vector for the latent variables in the state space
model \\(\mathrm{Mean} \left( \boldsymbol{\eta} \right)\\) is given by
\$\$ \mathrm{Mean} \left( \boldsymbol{\eta} \right) = \left(
\boldsymbol{I} - \boldsymbol{\beta} \right)^{-1} \boldsymbol{\alpha}
\$\$ where \\(\boldsymbol{\beta}\\) is the transition matrix relating
the values of the latent variables at the previous to the current time
point, \\(\boldsymbol{\alpha}\\) is a vector of constant values for the
dynamic model, and \\(\boldsymbol{I}\\) is an identity matrix.

The steady state exists only when the system is stable: all eigenvalues
of \\(\boldsymbol{\beta}\\) are less than 1 in absolute value. The
function stops when it is not.

## References

Chow, S.-M., Ho, M. R., Hamaker, E. L., & Dolan, C. V. (2010).
Equivalence and differences between structural equation modeling and
state-space modeling techniques. *Structural Equation Modeling: A
Multidisciplinary Journal*, 17(2), 303-332.
[doi:10.1080/10705511003661553](https://doi.org/10.1080/10705511003661553)

## See also

Other State Space Model Functions:
[`ProjectToStability()`](https://jeksterslab.github.io/simStateSpace/reference/ProjectToStability.md),
[`RealizedMoments()`](https://jeksterslab.github.io/simStateSpace/reference/RealizedMoments.md),
[`SSMCovEta()`](https://jeksterslab.github.io/simStateSpace/reference/SSMCovEta.md),
[`SSMCovY()`](https://jeksterslab.github.io/simStateSpace/reference/SSMCovY.md),
[`SSMInterceptEta()`](https://jeksterslab.github.io/simStateSpace/reference/SSMInterceptEta.md),
[`SSMInterceptY()`](https://jeksterslab.github.io/simStateSpace/reference/SSMInterceptY.md),
[`SSMMeanY()`](https://jeksterslab.github.io/simStateSpace/reference/SSMMeanY.md),
[`SimAlphaN()`](https://jeksterslab.github.io/simStateSpace/reference/SimAlphaN.md),
[`SimBetaN()`](https://jeksterslab.github.io/simStateSpace/reference/SimBetaN.md),
[`SimBetaN2()`](https://jeksterslab.github.io/simStateSpace/reference/SimBetaN2.md),
[`SimBetaNCovariate()`](https://jeksterslab.github.io/simStateSpace/reference/SimBetaNCovariate.md),
[`SimCovDiagN()`](https://jeksterslab.github.io/simStateSpace/reference/SimCovDiagN.md),
[`SimCovN()`](https://jeksterslab.github.io/simStateSpace/reference/SimCovN.md),
[`SimIotaN()`](https://jeksterslab.github.io/simStateSpace/reference/SimIotaN.md),
[`SimMVN()`](https://jeksterslab.github.io/simStateSpace/reference/SimMVN.md),
[`SimMuN()`](https://jeksterslab.github.io/simStateSpace/reference/SimMuN.md),
[`SimNuN()`](https://jeksterslab.github.io/simStateSpace/reference/SimNuN.md),
[`SimSSMFixed()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMFixed.md),
[`SimSSMIVary()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMIVary.md),
[`SpectralRadius()`](https://jeksterslab.github.io/simStateSpace/reference/SpectralRadius.md)

## Author

Ivan Jacob Agaloos Pesigan

## Examples

``` r
beta <- matrix(
  data = c(
    0.7, 0.5, -0.1,
    0.0, 0.6, 0.4,
    0.0, 0.0, 0.5
  ),
  nrow = 3
)
alpha <- rep(x = 1, times = 3)
SSMMeanEta(
  beta = beta,
  alpha = alpha
)
#> [1] 3.333333 6.666667 6.666667
```
