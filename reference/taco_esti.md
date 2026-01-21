# Estimate Genetic Covariance via Generalized LDSC

Estimates genetic covariance parameters between two populations using
generalized LD score regression (LDSC).

## Usage

``` r
taco_esti(
  sumstat1,
  sumstat2,
  ldscore1,
  ldscore2,
  ldscorex,
  reg_w1 = 1,
  reg_w2 = 1,
  reg_wx = 1,
  constrain_intercept = F,
  int1 = 1,
  int2 = 1,
  intx = 0,
  nblocks = 200,
  jknife = T
)
```

## Arguments

- sumstat1:

  Summary statistics (dataframe with columns Z, N) for population 1.

- sumstat2:

  Summary statistics (dataframe with columns Z, N) for population 2.

- ldscore1:

  LD scores for population 1.

- ldscore2:

  LD scores for population 2.

- ldscorex:

  Cross-population LD scores.

- reg_w1:

  Initial regression weights for population 1 (default 1).

- reg_w2:

  Initial regression weights for population 2 (default 1).

- reg_wx:

  Initial cross-population regression weights (default 1).

- constrain_intercept:

  Logical, whether to constrain the intercept (default FALSE).

- int1:

  Constrained intercept for population 1 (if constrain_intercept=TRUE).

- int2:

  Constrained intercept for population 2 (if constrain_intercept=TRUE).

- intx:

  Constrained intercept for cross-population (if
  constrain_intercept=TRUE).

- nblocks:

  Number of blocks for jackknife SE estimation (default 200).

- jknife:

  Logical, whether to perform jackknife SE estimation (default TRUE).

## Value

A list containing estimated coefficients for:

- tau1:

  Heritability estimates for population 1.

- tau2:

  Heritability estimates for population 2.

- theta:

  Genetic covariance estimates.
