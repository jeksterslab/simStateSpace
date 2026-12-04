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
[`RealizedMoments()`](https://jeksterslab.github.io/simStateSpace/reference/RealizedMoments.md),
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
#> [1] -0.000424663 -0.007642931  0.020353969
#> 
#> [[2]]
#> [1] -0.007388637 -0.005941744 -0.002036495
#> 
#> [[3]]
#> [1] -0.01196300 -0.03767241 -0.00628592
#> 
#> [[4]]
#> [1] -0.02903222 -0.04645658  0.02496761
#> 
#> [[5]]
#> [1] -1.337028e-05  9.022599e-03 -1.514441e-04
#> 
#> [[6]]
#> [1]  0.0351930324  0.0261907393 -0.0002533038
#> 
#> [[7]]
#> [1]  0.037017988 -0.020239207 -0.007091032
#> 
#> [[8]]
#> [1] -0.006947673 -0.006005511  0.013902247
#> 
#> [[9]]
#> [1] -0.01928887 -0.03903089  0.01714929
#> 
#> [[10]]
#> [1] -0.01045920 -0.01611635 -0.03299342
#> 
```
