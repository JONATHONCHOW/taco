# Compute LD Matrices and Adjusted Statistics for TACO

This function computes the necessary LD matrices (gene-level and
SNP-level) and predicts TWAS statistics using reference genotype data
and eQTL weights.

## Usage

``` r
taco_ld(
  gwas1_file,
  gwas2_file,
  eqtl1_file,
  eqtl2_file,
  plink_file,
  map_file,
  pop1 = "AFR",
  pop2 = "EUR",
  chr_i = NULL,
  minsnp = 2,
  cols_gwas1 = list(chr = "chr", pos38 = "pos38", eff = "eff", ref = "ref", beta =
    "beta", se = "se", N = "N"),
  cols_gwas2 = list(chr = "chr", pos38 = "pos38", eff = "eff", ref = "ref", beta =
    "beta", se = "se", N = "N"),
  cols_eqtl = list(gene = "gene", weight = "weight", eff = "eff", ref = "ref", pos38 =
    "pos38", chr = "chr"),
  cols_map = list(id = "id", pop = "pop")
)
```

## Arguments

- gwas1_file:

  Path to the Population 1 GWAS summary statistics.

- gwas2_file:

  Path to the Population 2 GWAS summary statistics.

- eqtl1_file:

  Path to the Population 1 eQTL weights.

- eqtl2_file:

  Path to the Population 2 eQTL weights.

- plink_file:

  Path to the reference PLINK file (including .bed, .bim, .fam).

- map_file:

  Path to the population map file (sample ID to population mapping).

- pop1:

  Character string for Population 1 label (default "AFR").

- pop2:

  Character string for Population 2 label (default "EUR").

- chr_i:

  Chromosome number/identifier. If provided, input GWAS and weights will
  be filtered to this chromosome.

- minsnp:

  Minimum number of SNPs required per gene (default 2).

- cols_gwas1:

  Named list of column names for `gwas1`. Must include: chr, pos38, eff
  (effect allele), ref (ref allele), beta, se, N.

- cols_gwas2:

  Named list of column names for `gwas2`. Must include: chr, pos38, eff
  (effect allele), ref (ref allele), beta, se, N.

- cols_eqtl:

  Named list of column names for weights. Must include: gene, weight,
  eff (effect allele), ref (ref allele), pos38, chr.

- cols_map:

  Named list of column names for population map. Must include: id, pop.

## Value

A list containing:

- G:

  Number of genes processed.

- p:

  Number of SNPs.

- snp_ref:

  Vector of reference SNPs used.

- idx_0af:

  Logical vector indicating SNPs with zero allele frequency.

- gene_chr:

  Vector of processed genes.

- outg:

  Vector of excluded genes.

- yhat1:

  Predicted expression matrix for Pop 1.

- yhat2:

  Predicted expression matrix for Pop 2.

- ztwas1:

  TWAS Z-scores for Pop 1.

- ztwas2:

  TWAS Z-scores for Pop 2.

- n_gwas1:

  Median GWAS sample size for Pop 1 genes.

- n_gwas2:

  Median GWAS sample size for Pop 2 genes.

- ld_gene:

  Matrix of gene-level LD (correlations).

- ld_snp:

  Matrix of SNP-level LD.
