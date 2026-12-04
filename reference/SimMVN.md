# Simulate Vectors from the Multivariate Normal Distribution

This function simulates random vectors from the multivariate normal
distribution.

## Usage

``` r
SimMVN(n, mu, sigma_l)
```

## Arguments

- n:

  Positive integer. Number of replications.

- mu:

  Numeric vector. Mean vector (\\(\boldsymbol{\mu}\\)).

- sigma_l:

  Numeric matrix. Cholesky factorization (`t(chol(sigma))`) of the
  variance-covariance matrix \\(\boldsymbol{\Sigma}\\).

## Value

Returns a list of random vectors.

## Details

Each of the `n` vectors is generated as \$\$ \boldsymbol{x}\_{r} =
\boldsymbol{\mu} + \boldsymbol{L} \boldsymbol{z}\_{r}, \quad
\mathrm{with} \quad \boldsymbol{z}\_{r} \sim \mathcal{N} \left(
\boldsymbol{0}, \boldsymbol{I} \right) \$\$ for \\(r = 1, \dots, n\\),
where \\(\boldsymbol{L}\\) is `sigma_l`, the lower triangular Cholesky
factor of \\(\boldsymbol{\Sigma} = \boldsymbol{L}
\boldsymbol{L}^{\prime}\\), so that \\( \boldsymbol{x}\_{r} \sim
\mathcal{N} \left( \boldsymbol{\mu}, \boldsymbol{\Sigma} \right) \\).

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
mu <- c(0, 0, 0)
sigma_l <- t(chol(0.001 * diag(3)))
SimMVN(n = n, mu = mu, sigma_l = sigma_l)
#> [[1]]
#> [1]  0.01728485 -0.03760413 -0.03808298
#> 
#> [[2]]
#> [1]  0.061629851  0.040313697 -0.004538301
#> 
#> [[3]]
#> [1]  0.04312636  0.03642369 -0.04622862
#> 
#> [[4]]
#> [1] -0.01278343  0.05579382 -0.01590096
#> 
#> [[5]]
#> [1]  0.044255540 -0.001990968  0.015839792
#> 
#> [[6]]
#> [1] -0.0204678927 -0.0018858936 -0.0004899828
#> 
#> [[7]]
#> [1]  0.03215916 -0.02281802  0.06228395
#> 
#> [[8]]
#> [1]  0.01529882 -0.01912386 -0.08453698
#> 
#> [[9]]
#> [1] -0.07097771  0.07578261  0.04264158
#> 
#> [[10]]
#> [1] -0.006819803 -0.005083729 -0.004876564
#> 
```
