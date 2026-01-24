# Quick start for TACO

## Introduction

TACO (Transcriptome-wide Analysis leveraging CO-regulation across
Populations) is a statistical framework for multi-population
transcriptome-wide association studies (TWASs). It integrates GWAS
summary statistics and eQTL weights from multiple populations to boost
statistical power for under-represented populations while controlling
for false positives arising from polygenic pleiotropy. This vignette
provides a quick start guide for running TACO.

### Installation

You can install TACO and its dependencies using `devtools`:

``` r
devtools::install_github("JONATHONCHOW/taco")
```

After installation, load the package:

``` r
library(taco)
```

The `taco` package provides functions for data analysis as well as
visualization.

### CLI

`taco` also provides a Command Line Interface (CLI).

After you install `taco`, an executable named `taco` should be available
in your `PATH`. You can verify the CLI installation by running:

``` bash
taco --help
```

In the following sections, we demonstrate TACO analysis using R
functions and CLI, respectively.

## Data Preparation

TACO requires GWAS summary statistics from two populations and
corresponding reference eQTL weights and LD reference panels.

### Input File Formats

Input files must contain specific columns as summarized below:

| File Type        | Required Columns | Description                                                |
|:-----------------|:-----------------|:-----------------------------------------------------------|
| **GWAS**         | `chr`            | Chromosome                                                 |
|                  | `pos38`          | Physical position (hg38 typically, but must match eQTL/LD) |
|                  | `eff`            | Effect allele                                              |
|                  | `ref`            | Reference allele                                           |
|                  | `beta`           | Effect size                                                |
|                  | `se`             | Standard error                                             |
|                  | `N`              | Sample size                                                |
| **eQTL Weights** | `gene`           | Gene identifier                                            |
|                  | `weight`         | eQTL effect size                                           |
|                  | `eff`            | Effect allele                                              |
|                  | `ref`            | Reference allele                                           |
|                  | `pos38`          | Physical position                                          |
|                  | `chr`            | Chromosome                                                 |
| **Map File**     | `id`             | Sample ID                                                  |
|                  | `pop`            | Population label                                           |

The LD reference panels should be in standard PLINK format
(.bed/.bim/.fam).

### Data Resources

We used the following datasets for demonstration:

- **UKBB Standing Height**: [Pan-UKBB (phenotype code:
  50)](https://pan.ukbb.broadinstitute.org/phenotypes)
- **AFR Height**: [GWAS Catalog
  (GCST90013466)](https://www.ebi.ac.uk/gwas/studies/GCST90013466)
- **MESA Reference**: [Araujo et al.,
  2023](https://www.cell.com/hgg-advances/fulltext/S2666-2477(23)00048-9)
- **TGP Reference**: [1000 Genomes Phase
  3](https://www.cog-genomics.org/plink/2.0/resources#phase3_1kg)

Our package provides the ancestry mapping file (id and pop)
`inst/extdata/popmap.txt` and gene mapping data `data/genemap.rda`.

**Note on Coordinates**: Ensure all genomic coordinates align to the
same build (e.g., hg38). For example, TGP and MESA might be on hg38,
while UKBB and some GWAS Catalog entries are on hg37. You can use
`liftOver` to convert coordinates (please replace the path with your
actual file path):

``` r
# Example using bigsnp to lift over coordinates
pos38 <- bigsnp::snp_modifyBuild(
  data.frame(chr = file$chr, pos = file$pos19),
  liftOver = "/path/to/liftOver",
  from = "hg19",
  to = "hg38"
)
```

## Running TACO via R functions

### Step 1: Calculate LD and Prepare Data

The function `taco_ld` is used to process LD and summary statistics.
Using the datasets mentioned above, the following code demonstrates
processing for chromosome 1 (please replace the paths with your actual
file paths).

``` r
taco_ld <- function(
    gwas1_file = "path/to/afr_height_gwas.txt.gz",
    gwas2_file = "path/to/eur_height_gwas.txt.gz",
    eqtl1_file = "path/to/afr_eqtl.txt.gz",
    eqtl2_file = "path/to/eur_eqtl.txt.gz",
    plink_file = "path/to/tgp_chr1",
    map_file = "path/to/popmap.txt",
    pop1 = "AFR",
    pop2 = "EUR",
    chr_i = 1,
    minsnp = 2,
    cols_gwas1 = list(chr = "chr", pos38 = "pos38", eff = "eff", ref = "ref", beta = "beta", se = "se", N = "N"),
    cols_gwas2 = list(chr = "chr", pos38 = "pos38", eff = "eff", ref = "ref", beta = "beta", se = "se", N = "N"),
    cols_eqtl = list(gene = "gene", weight = "weight", eff = "eff", ref = "ref", pos38 = "pos38", chr = "chr"),
    cols_map = list(id = "id", pop = "pop"))
```

Repeat this function for chromosomes 1-22 and save the output as `.RDS`
files for subsequent analysis. In this example, we assume the data has
been processed and we load the pre-calculated data files for chromosomes
1-22.

``` r
# Set path to example data
out_path <- system.file("extdata", "afr", package = "taco")

# Initialize containers
ztwas1 <- ztwas2 <- vector()
n_gwas1 <- n_gwas2 <- vector()
ld_gene1 <- ld_gene2 <- ld_gene12 <- vector()
ld_snp1 <- ld_snp2 <- ld_snp12 <- vector()
G <- 0
p <- 0
gene_use <- vector()

# Data loading loop
for (chr_i in 1:22) {
  # Load chromosome specific data
  data_file <- file.path(out_path, paste0("afr_height_chr", chr_i, ".RDS"))
  if (!file.exists(data_file)) next

  data <- readRDS(data_file)
  
  # Extract components
  ztwas1 <- c(ztwas1, data[[9]])
  ztwas2 <- c(ztwas2, data[[10]])
  n_gwas1 <- c(n_gwas1, data[[11]])
  n_gwas2 <- c(n_gwas2, data[[12]])
  
  ld_gene_tmp <- data[[13]]
  ld_snp_tmp <- data[[14]]
  
  ld_gene1 <- c(ld_gene1, ld_gene_tmp[, 1])
  ld_gene2 <- c(ld_gene2, ld_gene_tmp[, 2])
  ld_gene12 <- c(ld_gene12, ld_gene_tmp[, 3])
  
  ld_snp1 <- c(ld_snp1, ld_snp_tmp[, 1])
  ld_snp2 <- c(ld_snp2, ld_snp_tmp[, 2])
  ld_snp12 <- c(ld_snp12, ld_snp_tmp[, 3])
  
  G <- G + data[[1]]
  p <- p + data[[2]]
  gene_use <- c(gene_use, data[[5]][-unique(data[[6]])])
}

# Construct input matrices
betas_twas <- cbind(ztwas1 / sqrt(n_gwas1), ztwas2 / sqrt(n_gwas2))
ses_twas <- cbind(1 / sqrt(n_gwas1), 1 / sqrt(n_gwas2))
ld_gene <- cbind(ld_gene1, ld_gene2, ld_gene12)
ld_snp <- cbind(ld_snp1, ld_snp2, ld_snp12)
```

### Step 2: Parameter Estimation

TACO relies on estimating covariance components based on a linear model:

$$\begin{aligned}
 & {{\mathbb{E}}\left( {\widehat{\alpha}}_{1g}^{2} \right) \sim \omega_{\alpha 1}l_{G,g1} + \omega_{\gamma 1}l_{S,g1} + {\widehat{s}}_{1g}^{2}c_{1},} \\
 & {{\mathbb{E}}\left( {\widehat{\alpha}}_{2g}^{2} \right) \sim \omega_{\alpha 2}l_{G,g2} + \omega_{\gamma 2}l_{S,g2} + {\widehat{s}}_{2g}^{2}c_{2},} \\
 & {{\mathbb{E}}\left( {\widehat{\alpha}}_{1g}{\widehat{\alpha}}_{2g} \right) \sim \omega_{\alpha 12}l_{G,g12} + \omega_{\gamma 12}l_{S,g12} + {\widehat{s}}_{1g}{\widehat{s}}_{2g}c_{12}.}
\end{aligned}$$

We define the outcome $y$ (e.g., squared Z-scores) as a function of Gene
LD scores ($l_{G}$) and SNP LD scores ($l_{S}$):

$$y = \omega_{\alpha}l_{G} + \omega_{\gamma}l_{S} + \epsilon$$

Here, $\omega_{\alpha}$ represents the GReX variance and
$\omega_{\gamma}$ represents the polygenic pleiotropy variance. We
denote the design matrix as
$X = \left\lbrack l_{G},l_{S} \right\rbrack$.

We provide two methods for estimation: Joint Estimation and Marginal
Estimation.

#### Option 1: Joint Estimation

The joint estimation method accounts for both $\mathbf{\Omega}_{\alpha}$
and $\mathbf{\Omega}_{\gamma}$ simultaneously. It is unbiased, but the
variance of the estimator is inflated by the correlation
($r_{l_{G},l_{S}}$) between the predictors (Gene and SNP LD scores).
This is evident from the derivation of the variance of the estimator:

$$\begin{aligned}
{\text{Var}\left( \widehat{\mathbf{ω}} \right)} & {= \left( X^{\top}X \right)^{- 1}\text{Var}(y)} \\
 & {\approx \begin{bmatrix}
{\text{Var}\left( l_{G} \right)} & {\text{Cov}\left( l_{G},l_{S} \right)} \\
{\text{Cov}\left( l_{S},l_{G} \right)} & {\text{Var}\left( l_{S} \right)}
\end{bmatrix}^{- 1}\sigma^{2}} \\
 & {= \frac{1}{\text{Var}\left( l_{G} \right)\text{Var}\left( l_{S} \right) - \text{Cov}\left( l_{G},l_{S} \right)^{2}}\begin{bmatrix}
{\text{Var}\left( l_{S} \right)} & {- \text{Cov}\left( l_{G},l_{S} \right)} \\
{- \text{Cov}\left( l_{S},l_{G} \right)} & {\text{Var}\left( l_{G} \right)}
\end{bmatrix}\sigma^{2}} \\
 & {= \frac{1}{\text{Var}\left( l_{G} \right)\text{Var}\left( l_{S} \right)\left( 1 - \frac{\text{Cov}\left( l_{G},l_{S} \right)^{2}}{\text{Var}\left( l_{G} \right)\text{Var}\left( l_{S} \right)} \right)}\begin{bmatrix}
\ldots
\end{bmatrix}\sigma^{2}} \\
 & {\propto \frac{1}{1 - r_{l_{G},l_{S}}^{2}}}
\end{aligned}$$ We use `taco_esti` for estimation:

``` r
# Create null model matrix for later use
Omega0_alt <- Omega0_grex <- matrix(c(1e-12, 1e-20, 1e-20, 1e-12), 2, 2)

# Select null SNPs for intercept estimation
idx_null <- which(ztwas1^2 < 10 & ztwas2^2 < 10)

# Step 1: Estimate intercepts using free intercept model on null subset
para_est_freeint1 <- taco_esti(
  data.frame(Z = ztwas1, N = n_gwas1)[idx_null, ],
  data.frame(Z = ztwas2, N = n_gwas2)[idx_null, ],
  cbind(ld_gene[, 1], ld_snp[, 1])[idx_null, ],
  cbind(ld_gene[, 2], ld_snp[, 2])[idx_null, ],
  cbind(ld_gene[, 3], ld_snp[, 3])[idx_null, ],
  constrain_intercept = FALSE
)

# Step 2: Estimate parameters with constrained intercepts using full data
para_est_freeint2 <- taco_esti(
  data.frame(Z = ztwas1, N = n_gwas1),
  data.frame(Z = ztwas2, N = n_gwas2),
  cbind(ld_gene[, 1], ld_snp[, 1]),
  cbind(ld_gene[, 2], ld_snp[, 2]),
  cbind(ld_gene[, 3], ld_snp[, 3]),
  int1 = para_est_freeint1$tau1$coefs[1],
  int2 = para_est_freeint1$tau2$coefs[1],
  intx = 0,
  constrain_intercept = TRUE
)

# Joint Estimation outputs
Sigmahat <- matrix(c(
  para_est_freeint2$tau1$coefs[1],
  para_est_freeint2$theta$coefs[1],
  para_est_freeint2$theta$coefs[1],
  para_est_freeint2$tau2$coefs[1]
), 2, 2)

Omegahat_grex <- matrix(c(
  G * para_est_freeint2$tau1$coefs[2],
  G * para_est_freeint2$theta$coefs[2],
  G * para_est_freeint2$theta$coefs[2],
  G * para_est_freeint2$tau2$coefs[2]
), 2, 2)

Omegahat_alt <- matrix(c(
  p * para_est_freeint2$tau1$coefs[3],
  p * para_est_freeint2$theta$coefs[3],
  p * para_est_freeint2$theta$coefs[3],
  p * para_est_freeint2$tau2$coefs[3]
), 2, 2)
```

#### Option 2: Marginal Estimation (Default)

Alternatively, parameters can be estimated using marginal regression.
While joint estimation is theoretically sound, it can sometimes lead to
instability (e.g., negative variance estimates) in scenarios with
insufficient power, which is common in under-represented populations.

Therefore, we use Marginal Estimation, which runs separate regressions
for Gene and SNP components:

$$\begin{array}{r}
{y = \omega_{\alpha}^{\text{marg}}l_{G} + \epsilon_{G}} \\
{y = \omega_{\gamma}^{\text{marg}}l_{S} + \epsilon_{S}}
\end{array}$$

When Gene and SNP components are independent (i.e.,
$\text{Cov}\left( l_{G},l_{S} \right) = 0$), the joint and marginal
estimates are equivalent:

$$\begin{aligned}
\begin{bmatrix}
{\widehat{\omega}}_{\alpha} \\
{\widehat{\omega}}_{\gamma}
\end{bmatrix}_{\text{joint}} & {= \left( X^{\top}X \right)^{- 1}X^{\top}y \approx \begin{bmatrix}
{l_{G}^{\top}l_{G}} & {l_{G}^{\top}l_{S}} \\
{l_{S}^{\top}l_{G}} & {l_{S}^{\top}l_{S}}
\end{bmatrix}^{- 1}\begin{bmatrix}
{l_{G}^{\top}y} \\
{l_{S}^{\top}y}
\end{bmatrix}} \\
 & {= \begin{bmatrix}
{l_{G}^{\top}l_{G}} & 0 \\
0 & {l_{S}^{\top}l_{S}}
\end{bmatrix}^{- 1}\begin{bmatrix}
{l_{G}^{\top}y} \\
{l_{S}^{\top}y}
\end{bmatrix} = \begin{bmatrix}
{\left( l_{G}^{\top}l_{G} \right)^{- 1}l_{G}^{\top}y} \\
{\left( l_{S}^{\top}l_{S} \right)^{- 1}l_{S}^{\top}y}
\end{bmatrix} = \begin{bmatrix}
{\widehat{\omega}}_{\alpha} \\
{\widehat{\omega}}_{\gamma}
\end{bmatrix}_{\text{marg}}}
\end{aligned}$$

However, when they are not independent, marginal estimates can be biased
due to the correlation. We can derive this bias by substituting the true
model (joint model) into the marginal estimator’s expectation:

The marginal estimator for the Gene component is derived from the
regression of $y$ on $l_{G}$:
$${\widehat{\omega}}_{\alpha}^{\text{marg}} = \frac{\text{Cov}\left( l_{G},y \right)}{\text{Var}\left( l_{G} \right)}$$

Using the true model defined above
($y = \omega_{\alpha}l_{G} + \omega_{\gamma}l_{S} + \epsilon$), we
substitute $y$:

$$\begin{aligned}
{{\mathbb{E}}\left\lbrack {\widehat{\omega}}_{\alpha}^{\text{marg}} \right\rbrack} & {= \frac{\text{Cov}\left( l_{G},\omega_{\alpha}l_{G} + \omega_{\gamma}l_{S} \right)}{\text{Var}\left( l_{G} \right)}} \\
 & {= \frac{\omega_{\alpha}\text{Var}\left( l_{G} \right) + \omega_{\gamma}\text{Cov}\left( l_{G},l_{S} \right)}{\text{Var}\left( l_{G} \right)}} \\
 & {= \omega_{\alpha} + \omega_{\gamma}\frac{\text{Cov}\left( l_{G},l_{S} \right)}{\text{Var}\left( l_{G} \right)}}
\end{aligned}$$

Thus, the bias is proportional to the covariance between Gene and SNP LD
scores scaled by the variance of the Gene LD score.

``` r
# Check correlation between Gene LD and SNP LD
cor(ld_gene[, 1], ld_snp[, 1]) # AFR
#> [1] 0.2160609
cor(ld_gene[, 2], ld_snp[, 2]) # EUR
#> [1] 0.2027656
```

The correlation is typically moderate (e.g., ~0.2), so the bias is
usually not severe. To ensure stability, we use Marginal Estimation as
the default method.

``` r
# Step 1: Estimate Gene parameters (Marginal) on null data for intercepts
para_est_freeint1_gene <- taco_esti(
  data.frame(Z = ztwas1, N = n_gwas1)[idx_null, ],
  data.frame(Z = ztwas2, N = n_gwas2)[idx_null, ],
  cbind(ld_gene[, 1])[idx_null, ],
  cbind(ld_gene[, 2])[idx_null, ],
  cbind(ld_gene[, 3])[idx_null, ],
  constrain_intercept = FALSE
)

# Step 2: Estimate SNP parameters (Marginal)
para_est_freeint2_snp <- taco_esti(
  data.frame(Z = ztwas1, N = n_gwas1),
  data.frame(Z = ztwas2, N = n_gwas2),
  cbind(ld_snp[, 1]),
  cbind(ld_snp[, 2]),
  cbind(ld_snp[, 3]),
  int1 = para_est_freeint1_gene$tau1$coefs[1],
  int2 = para_est_freeint1_gene$tau2$coefs[1],
  intx = 0,
  constrain_intercept = TRUE
)

# Step 3: Estimate Gene parameters (Marginal)
para_est_freeint2_gene <- taco_esti(
  data.frame(Z = ztwas1, N = n_gwas1),
  data.frame(Z = ztwas2, N = n_gwas2),
  cbind(ld_gene[, 1]),
  cbind(ld_gene[, 2]),
  cbind(ld_gene[, 3]),
  int1 = para_est_freeint1_gene$tau1$coefs[1],
  int2 = para_est_freeint1_gene$tau2$coefs[1],
  intx = 0,
  constrain_intercept = TRUE
)

# Marginal Estimation outputs
Sigmahat <- matrix(c(
  para_est_freeint2_snp$tau1$coefs[1],
  para_est_freeint2_snp$theta$coefs[1],
  para_est_freeint2_snp$theta$coefs[1],
  para_est_freeint2_snp$tau2$coefs[1]
), 2, 2)

Omegahat_grex <- matrix(c(
  G * para_est_freeint2_gene$tau1$coefs[2],
  G * para_est_freeint2_gene$theta$coefs[2],
  G * para_est_freeint2_gene$theta$coefs[2],
  G * para_est_freeint2_gene$tau2$coefs[2]
), 2, 2)

Omegahat_alt <- matrix(c(
  p * para_est_freeint2_snp$tau1$coefs[2],
  p * para_est_freeint2_snp$theta$coefs[2],
  p * para_est_freeint2_snp$theta$coefs[2],
  p * para_est_freeint2_snp$tau2$coefs[2]
), 2, 2)
```

#### Construct Covariance Matrices

We construct the final covariance matrices and ensure they satisfy
biological constraints (e.g., non-negative variances, and reasonable
off-diagonal elements).

``` r
# Constraint 1: Residual variance >= 1
Sigmahat[1, 1] <- ifelse(Sigmahat[1, 1] < 1, 1, Sigmahat[1, 1])
Sigmahat[2, 2] <- ifelse(Sigmahat[2, 2] < 1, 1, Sigmahat[2, 2])

# Constraint 2: Non-negative SNP genetic variance and valid correlation
Omegahat_alt[1, 1] <- ifelse(Omegahat_alt[1, 1] < 1e-12, 1e-12, Omegahat_alt[1, 1])
Omegahat_alt[2, 2] <- ifelse(Omegahat_alt[2, 2] < 1e-12, 1e-12, Omegahat_alt[2, 2])
ralt <- abs(Omegahat_alt[1, 2]) / sqrt(Omegahat_alt[1, 1] * Omegahat_alt[2, 2])
ralt <- ifelse(ralt > 1, 1, ralt)
covalt <- ralt * sqrt(Omegahat_alt[1, 1] * Omegahat_alt[2, 2])
Omegahat_alt <- matrix(c(Omegahat_alt[1, 1], covalt, covalt, Omegahat_alt[2, 2]), 2, 2)

# Constraint 3: Non-negative Gene genetic variance and valid correlation
Omegahat_grex[1, 1] <- ifelse(Omegahat_grex[1, 1] < 1e-12, 1e-12, Omegahat_grex[1, 1])
Omegahat_grex[2, 2] <- ifelse(Omegahat_grex[2, 2] < 1e-12, 1e-12, Omegahat_grex[2, 2])
rgrex <- abs(Omegahat_grex[1, 2]) / sqrt(Omegahat_grex[1, 1] * Omegahat_grex[2, 2])
rgrex <- ifelse(rgrex > 1, 1, rgrex)
covgrex <- rgrex * sqrt(Omegahat_grex[1, 1] * Omegahat_grex[2, 2])
Omegahat_grex <- matrix(c(Omegahat_grex[1, 1], covgrex, covgrex, Omegahat_grex[2, 2]), 2, 2)
```

### Step 3: GMM and Testing

Next, we apply the Generalized Method of Moments (GMM) to obtain the
TACO estimator. The formula is as follows:

$$\begin{aligned}
{\widehat{\alpha}}_{1g}^{\text{TACO}} & {= \arg\min\limits_{\alpha}m(\alpha)^{\top}\mathbf{\Lambda}_{1}m(\alpha) = \left( \frac{{\mathbf{ω}}_{\alpha g, \cdot 1}^{\top}}{\omega_{\alpha g,11}}\mathbf{\Lambda}_{1}\frac{{\mathbf{ω}}_{\alpha g, \cdot 1}}{\omega_{\alpha g,11}} \right)^{- 1}\frac{{\mathbf{ω}}_{\alpha g, \cdot 1}^{\top}}{\omega_{\alpha g,11}}\mathbf{\Lambda}_{1}\begin{bmatrix}
{\widehat{\alpha}}_{1g} \\
{\widehat{\alpha}}_{2g}
\end{bmatrix},} \\
{\text{Var}\left( {\widehat{\alpha}}_{1g}^{\text{TACO}} \right)} & {= \left\lbrack \frac{\partial m(\alpha)^{\top}}{\partial\alpha}\mathbf{\Lambda}_{1}\frac{\partial m(\alpha)}{\partial\alpha} \right\rbrack^{- 1} = \left\lbrack \frac{{\mathbf{ω}}_{\alpha g, \cdot 1}^{\top}}{\omega_{\alpha g,11}}\mathbf{\Lambda}_{1}\frac{{\mathbf{ω}}_{\alpha g, \cdot 1}}{\omega_{\alpha g,11}} \right\rbrack^{- 1}.}
\end{aligned}$$

We calculate statistics for TACO, TACO ($\rho_{\alpha}$ = 0), TACO
($\mathbf{\Omega}_{\gamma}$ = 0), TWAS.

``` r
# TACO
out_gmm <- taco_gmm(betas_twas, ses_twas, ld_gene, ld_snp, Omegahat_grex / G, Omegahat_alt / p, Sigmahat)
# TACO (rho_alpha = 0)
out_grex0 <- taco_gmm(betas_twas, ses_twas, ld_gene, ld_snp, Omega0_grex, Omegahat_alt / p, Sigmahat)
# TACO (Omega_gamma = 0)
out_alt0 <- taco_gmm(betas_twas, ses_twas, ld_gene, ld_snp, Omegahat_grex / G, Omega0_alt, Sigmahat)
# TWAS
ptwas1 <- 2 * pnorm(abs(ztwas1), lower.tail = F)
ptwas2 <- 2 * pnorm(abs(ztwas2), lower.tail = F)
```

## Running TACO via CLI

This section mirrors the three-step workflow above, but runs end-to-end.

### Quick example

``` bash
taco \
  --gwas1 afr_height_gwas.txt.gz \
  --gwas2 eur_height_gwas.txt.gz \
  --eqtl1 afr_eqtl.txt.gz \
  --eqtl2 eur_eqtl.txt.gz \
  --plink-prefix /path/to/tgp_chr{CHR} \
  --map popmap.txt \
  --pop1 AFR --pop2 EUR \
  --chr 1-22 \
  --method marginal \
  --parallel-chr TRUE --ncores 8 \
  --out taco_out --prefix height
```

### Input files

The CLI expects the same inputs as
[`taco_ld()`](https://jonathonchow.github.io/taco/reference/taco_ld.md)
(GWAS + eQTL + PLINK reference + population map). Column names can be
customized with `--cols-gwas1`, `--cols-gwas2`, `--cols-eqtl`,
`--cols-map`.

#### GWAS summary statistics (two populations)

Required columns (default names in parentheses):

- Chromosome (`chr`)
- Position (`pos38`)
- Effect allele (`eff`)
- Reference allele (`ref`)
- Effect size (`beta`)
- Standard error (`se`)
- Sample size (`N`)

Example override:

``` bash
--cols-gwas1 chr=CHR,pos38=BP,eff=A1,ref=A2,beta=BETA,se=SE,N=N
```

#### eQTL weights (two populations)

Required columns (default names in parentheses):

- Gene ID (`gene`)
- Weight (`weight`)
- Effect allele (`eff`)
- Reference allele (`ref`)
- Position (`pos38`)
- Chromosome (`chr`)

#### LD reference (PLINK)

Provide `--plink-prefix`:

- If you pass a template containing `{CHR}`, the CLI will substitute it
  for each chromosome. Example: `/path/to/tgp_chr{CHR}`.
- If you pass a single prefix without `{CHR}`, it will be used for all
  chromosomes.

#### Population map

Tab-delimited file with at least:

- Sample ID (`id`)
- Population label (`pop`)

The package ships an example at `inst/extdata/popmap.txt`.

### Output files

The CLI creates an output directory `--out` containing:

- `<prefix>.log`: run log (start/end time + per-chr progress + parameter
  estimates).
- `<prefix>_results.rds`: a single RDS containing inputs + results.
- `<prefix>_pvalues.tsv`: tab-separated p-value table.
- `per_chr/`: per-chromosome intermediate RDS output (optional).

### Show all options

``` bash
taco --help
```

## Results

### Basic Statistics

We can inspect the estimated matrices and the number of significant
genes identified.

``` r
# Estimated Matrices
matrix_stats <- data.frame(
  Matrix = c("Omegahat_grex", "Omegahat_alt", "Sigmahat"),
  EUR_Var = c(Omegahat_grex[2, 2], Omegahat_alt[2, 2], Sigmahat[2, 2]),
  AFR_Var = c(Omegahat_grex[1, 1], Omegahat_alt[1, 1], Sigmahat[1, 1]),
  Covariance = c(Omegahat_grex[1, 2], Omegahat_alt[1, 2], Sigmahat[1, 2])
)
knitr::kable(matrix_stats, caption = "Estimated Parameter Matrices")
```

| Matrix        |   EUR_Var |   AFR_Var | Covariance |
|:--------------|----------:|----------:|-----------:|
| Omegahat_grex | 0.0780181 | 0.0300965 |  0.0385959 |
| Omegahat_alt  | 0.2461406 | 0.0891091 |  0.1480992 |
| Sigmahat      | 2.1608030 | 1.1286582 |  0.0000000 |

Estimated Parameter Matrices

``` r
# Correlation of Omegahat_grex
om_grex_corr <- abs(Omegahat_grex[1, 2]) / sqrt(Omegahat_grex[1, 1] * Omegahat_grex[2, 2])
print(paste0("Correlation of GReX = ", round(om_grex_corr, 4)))
#> [1] "Correlation of GReX = 0.7965"
```

``` r
# Significance Counts (Bonferroni threshold)
threshold <- 0.05 / G
sig_counts <- data.frame(
  Method = c("TACO", "TACO (rho_alpha = 0)", "TACO (Omega_gamma = 0)", "TWAS"),
  Significant_Genes = c(
    length(which(out_gmm$p[, 1] <= threshold)),
    length(which(out_grex0$p[, 1] <= threshold)),
    length(which(out_alt0$p[, 1] <= threshold)),
    length(which(ptwas1 <= threshold))
  )
)
knitr::kable(sig_counts, caption = "Significant Genes (Bonferroni Threshold)")
```

| Method                 | Significant_Genes |
|:-----------------------|------------------:|
| TACO                   |                 8 |
| TACO (rho_alpha = 0)   |                 2 |
| TACO (Omega_gamma = 0) |                36 |
| TWAS                   |                15 |

Significant Genes (Bonferroni Threshold)

Then, we prepare the data for visualization:

``` r
data <- list(
  taco = out_gmm$p[, 1],
  grex0 = out_grex0$p[, 1],
  alt0 = out_alt0$p[, 1],
  twas = ptwas1,
  gene_use = gene_use
)
```

### QQ Plot

We visualize the $p$-value distribution using `plot_qq` to compare TACO,
TACO ($\rho_{\alpha}$ = 0), TACO ($\mathbf{\Omega}_{\gamma}$ = 0), and
TWAS.

``` r
pslist <- list(
  data$taco[is.finite(data$taco)],
  data$grex0[is.finite(data$grex0)],
  data$alt0[is.finite(data$alt0)],
  data$twas[is.finite(data$twas)]
)
fig <- plot_qq(
  ps_list = pslist,
  methods = c(
    "TACO",
    expression("TACO (" * rho[alpha] * " = 0)"),
    expression("TACO (" * Omega[gamma] * " = 0)"),
    "TWAS"
  ),
  plot_colors = c("#FF7F00", "#377EB8", "#F781BF", "#4DAF4A")
)
print(fig)
```

![](taco_files/figure-html/qqplot-1.png)

### Scatter Plot

Visualize the comparison between TACO and TACO ($\rho_{\alpha}$ = 0)
using `plot_scat`.

``` r
idx <- match(data$gene_use, genemap$gene_id)
gene_names <- genemap$gene_name[idx]

keep <- !is.na(gene_names)
gene_names <- gene_names[keep]
ps1 <- data$taco[keep]
ps2 <- data$grex0[keep]

fig <- plot_scat(
  ps1 = ps1,
  ps2 = ps2,
  gene = gene_names,
  methods = c("TACO", expression("TACO (" * rho[alpha] * " = 0)"))
)
print(fig)
```

![](taco_files/figure-html/scatplot-1.png)

### Manhattan Plot

Finally, we visualize the results using a Manhattan plot to compare TACO
and TACO ($\rho_{\alpha}$ = 0) using `plot_mh`.

``` r
idx <- match(data$gene_use, genemap$gene_id)
genelist <- data.frame(
  chr = genemap$chr[idx],
  pos38 = genemap$start[idx],
  gene = genemap$gene_name[idx]
)
keep <- complete.cases(genelist)
genelist <- genelist[keep, ]
ps1 <- data$taco[keep]
ps2 <- data$grex0[keep]

fig <- plot_mh(
  ps1 = ps1,
  ps2 = ps2,
  gene_list = genelist,
  methods = c("TACO", expression("TACO (" * rho[alpha] * " = 0)"))
)
print(fig)
```

![](taco_files/figure-html/manhattan-1.png)
