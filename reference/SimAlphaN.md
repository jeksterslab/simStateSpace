# Simulate Intercept Vectors in a Discrete-Time Vector Autoregressive Model from the Multivariate Normal Distribution

This function simulates random intercept vectors in a discrete-time
vector autoregressive model from the multivariate normal distribution.

## Usage

``` r
SimAlphaN(n, alpha, vcov_alpha_l)
```

## Arguments

- n:

  Positive integer. Number of replications.

- alpha:

  Numeric vector. Intercept (\\(\boldsymbol{\alpha}\\)).

- vcov_alpha_l:

  Numeric matrix. Cholesky factorization (`t(chol(vcov_alpha))`) of the
  sampling variance-covariance matrix of \\(\boldsymbol{\alpha}\\).

## Value

Returns a list of random intercept vectors.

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
[`SSMMeanEta()`](https://jeksterslab.github.io/simStateSpace/reference/SSMMeanEta.md),
[`SSMMeanY()`](https://jeksterslab.github.io/simStateSpace/reference/SSMMeanY.md),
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
n <- 10
alpha <- c(0, 0, 0)
vcov_alpha_l <- t(chol(0.001 * diag(3)))
SimAlphaN(n = n, alpha = alpha, vcov_alpha_l = vcov_alpha_l)
#> [[1]]
#> [1] -0.010757652  0.055779279  0.002753871
#> 
#> [[2]]
#> [1] -0.001902644  0.022202426 -0.034545058
#> 
#> [[3]]
#> [1] -0.0267871122  0.0009117024 -0.0068826607
#> 
#> [[4]]
#> [1] -0.00611928  0.03877220  0.01899619
#> 
#> [[5]]
#> [1] -0.02993754  0.04954367  0.02516962
#> 
#> [[6]]
#> [1] -0.063587461 -0.033909798 -0.002600092
#> 
#> [[7]]
#> [1] 0.026133074 0.009433989 0.010435534
#> 
#> [[8]]
#> [1] -0.04143546 -0.03812181 -0.01507052
#> 
#> [[9]]
#> [1]  0.01621385 -0.03006637 -0.05418579
#> 
#> [[10]]
#> [1] 0.04839331 0.01239709 0.01222807
#> 
```
