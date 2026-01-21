# Generalized Method of Moments (GMM) for TACO

Performs GMM estimation to integrate TWAS summary statistics across
populations, accounting for gene co-regulation and polygenic pleiotropy.

## Usage

``` r
taco_gmm(betas, ses, ld_gene, ld_snp, Omega_gene, Omega_snp, Sigma)
```

## Arguments

- betas:

  A numeric matrix of dimensions `G x 2`, containing the effect sizes
  (betas) for `G` genes across 2 populations.

- ses:

  A numeric matrix of dimensions `G x 2`, containing the standard errors
  of the effect sizes.

- ld_gene:

  A numeric matrix of dimensions `G x 3` representing gene-level
  LD/correlation information. Columns correspond to `ld_gene1`,
  `ld_gene2`, and `ld_gene12`.

- ld_snp:

  A numeric matrix of dimensions `G x 3` representing SNP-level
  LD/correlation information. Columns correspond to `ld_snp1`,
  `ld_snp2`, and `ld_snp12`.

- Omega_gene:

  A `2 x 2` matrix representing the covariance of Genetically Regulated
  Expression (GReX) effects.

- Omega_snp:

  A `2 x 2` matrix representing the covariance of SNP effects (polygenic
  pleiotropy).

- Sigma:

  A `2 x 2` matrix representing the covariance of residual errors.

## Value

A list containing the following components (each is a `G x 2` matrix):

- betahat:

  The adjusted effect sizes.

- se:

  The estimated standard errors of the adjusted effect sizes.

- z:

  The z-scores calculated as `betahat / se`.

- p:

  The two-sided p-values derived from the z-scores.
