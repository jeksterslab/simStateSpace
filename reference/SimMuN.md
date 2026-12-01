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
#> [1]  0.12793894  0.06365068 -0.02672761
#> 
#> [[2]]
#> [1] 0.04446026 0.01528052 0.01359743
#> 
#> [[3]]
#> [1]  0.03990129 -0.03656075 -0.02918724
#> 
#> [[4]]
#> [1] -0.053777657  0.025026212 -0.003610456
#> 
#> [[5]]
#> [1] -0.0003592364 -0.0106007950 -0.0338327616
#> 
#> [[6]]
#> [1] -0.02468958  0.01017301 -0.04126546
#> 
#> [[7]]
#> [1] -0.008044810 -0.009975384  0.001085200
#> 
#> [[8]]
#> [1]  0.001591918 -0.007051113  0.028669449
#> 
#> [[9]]
#> [1] -0.004165489 -0.022180558  0.005412362
#> 
#> [[10]]
#> [1]  0.003646378 -0.032267801 -0.006642710
#> 
```
