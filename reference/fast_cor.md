# Fast Pearson correlation (Rcpp)

Fast computation of Pearson correlation coefficients.

## Usage

``` r
fast_cor(Y, X = NULL)
```

## Arguments

- Y:

  A numeric matrix. If `X` is `NULL`, this is treated as `X`.

- X:

  Optional numeric matrix.

## Value

A numeric matrix of correlations.

## Details

This is a performance-oriented alternative to
[`stats::cor`](https://rdrr.io/r/stats/cor.html) used in `taco_ld` /
CLI. It supports:

- `fast_cor(X)`: correlation among columns of `X`

- `fast_cor(Y, X)`: cross-correlation between columns of `Y` and `X`

## Examples

``` r
set.seed(1)
X <- matrix(rnorm(20000), 200, 100)
Y <- matrix(rnorm(12000), 200, 60)

# correctness
C1 <- fast_cor(X)
C2 <- stats::cor(X)
max(abs(C1 - C2))
#> [1] 0

Cx1 <- fast_cor(Y, X)
Cx2 <- stats::cor(Y, X)
max(abs(Cx1 - Cx2))
#> [1] 0

# timing (small benchmark; adjust sizes on your workstation)
system.time(stats::cor(X))
#>    user  system elapsed 
#>   0.002   0.000   0.002 
system.time(fast_cor(X))
#>    user  system elapsed 
#>   0.002   0.000   0.002 
```
