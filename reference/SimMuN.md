# Simulate Set Point Vectors from the Multivariate Normal Distribution

This function simulates random set point vectors from the multivariate
normal distribution.

## Usage

``` r
SimMuN(n, mu, vcov_mu_l)
```

## Arguments

- n:

  Positive integer. Number of replications.

- mu:

  Numeric vector. Set point (\\(\boldsymbol{\mu}\\)).

- vcov_mu_l:

  Numeric matrix. Cholesky factorization (`t(chol(vcov_mu))`) of the
  sampling variance-covariance matrix of \\(\boldsymbol{\mu}\\).

## Value

Returns a list of random set point vectors.

## References

Chow, S.-M., Ho, M. R., Hamaker, E. L., & Dolan, C. V. (2010).
Equivalence and differences between structural equation modeling and
state-space modeling techniques. *Structural Equation Modeling: A
Multidisciplinary Journal*, 17(2), 303-332.
[doi:10.1080/10705511003661553](https://doi.org/10.1080/10705511003661553)

## See also

Other State Space Model Functions:
[`ProjectToStability()`](https://jeksterslab.github.io/simStateSpace/reference/ProjectToStability.md),
[`SSMCovEta()`](https://jeksterslab.github.io/simStateSpace/reference/SSMCovEta.md),
[`SSMCovY()`](https://jeksterslab.github.io/simStateSpace/reference/SSMCovY.md),
[`SSMInterceptEta()`](https://jeksterslab.github.io/simStateSpace/reference/SSMInterceptEta.md),
[`SSMInterceptY()`](https://jeksterslab.github.io/simStateSpace/reference/SSMInterceptY.md),
[`SSMMeanEta()`](https://jeksterslab.github.io/simStateSpace/reference/SSMMeanEta.md),
[`SSMMeanY()`](https://jeksterslab.github.io/simStateSpace/reference/SSMMeanY.md),
[`SimAlphaN()`](https://jeksterslab.github.io/simStateSpace/reference/SimAlphaN.md),
[`SimBetaN()`](https://jeksterslab.github.io/simStateSpace/reference/SimBetaN.md),
[`SimBetaN2()`](https://jeksterslab.github.io/simStateSpace/reference/SimBetaN2.md),
[`SimBetaNCovariate()`](https://jeksterslab.github.io/simStateSpace/reference/SimBetaNCovariate.md),
[`SimCovDiagN()`](https://jeksterslab.github.io/simStateSpace/reference/SimCovDiagN.md),
[`SimCovN()`](https://jeksterslab.github.io/simStateSpace/reference/SimCovN.md),
[`SimIotaN()`](https://jeksterslab.github.io/simStateSpace/reference/SimIotaN.md),
[`SimMVN()`](https://jeksterslab.github.io/simStateSpace/reference/SimMVN.md),
[`SimNuN()`](https://jeksterslab.github.io/simStateSpace/reference/SimNuN.md),
[`SimSSMFixed()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMFixed.md),
[`SimSSMIVary()`](https://jeksterslab.github.io/simStateSpace/reference/SimSSMIVary.md),
[`SpectralRadius()`](https://jeksterslab.github.io/simStateSpace/reference/SpectralRadius.md)

## Author

Ivan Jacob Agaloos Pesigan

## Examples

``` r
n <- 10
mu <- c(0, 0, 0)
vcov_mu_l <- t(chol(0.001 * diag(3)))
SimMuN(n = n, mu = mu, vcov_mu_l = vcov_mu_l)
#> [[1]]
#> [1]  0.004195649 -0.022878205  0.052008113
#> 
#> [[2]]
#> [1]  0.01108836 -0.02994697  0.01811022
#> 
#> [[3]]
#> [1]  0.005058385 -0.048432858  0.025792010
#> 
#> [[4]]
#> [1]  0.01735349 -0.03685342  0.01468496
#> 
#> [[5]]
#> [1] 0.01274581 0.01093565 0.02903878
#> 
#> [[6]]
#> [1] -0.004008343  0.025064182  0.063727909
#> 
#> [[7]]
#> [1]  0.010631861  0.007198799 -0.033914896
#> 
#> [[8]]
#> [1] -0.034511046  0.001020017  0.008503482
#> 
#> [[9]]
#> [1] -0.080797255  0.012859861 -0.007423875
#> 
#> [[10]]
#> [1] -0.02193760 -0.00686005 -0.01838142
#> 
```
