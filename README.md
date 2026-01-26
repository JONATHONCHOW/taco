
<!-- README.md is generated from README.Rmd. Please edit that file -->

# TACO: Leveraging Trans-Ancestry Gene Co-Regulation for Transcriptome-Wide Association Studies

<!-- badges: start -->

![GitHub repo
size](https://img.shields.io/github/repo-size/JONATHONCHOW/taco)
![GitHub last
commit](https://img.shields.io/github/last-commit/JONATHONCHOW/taco)
![GitHub
License](https://img.shields.io/github/license/JONATHONCHOW/taco)
![GitHub Repo
stars](https://img.shields.io/github/stars/JONATHONCHOW/taco) ![GitHub
forks](https://img.shields.io/github/forks/JONATHONCHOW/taco)
<!-- badges: end -->

## Introduction

TACO (**T**rans-**A**ncestry gene **CO**-regulation) is a statistical
framework for multi-population transcriptome-wide association studies
(TWASs). It integrates GWAS summary statistics and eQTL weights from
multiple populations to boost statistical power for under-represented
populations while controlling for false positives arising from polygenic
pleiotropy.

TACO employs a novel statistical model with several unique features:

-   TACO jointly models transcriptome-wide regulatory effects, allowing
    it to borrow gene co-regulation information across populations to
    boost statistical power for under-represented populations.
-   Unlike existing TWAS methods that assume exclusive contribution of
    regulatory effects on phenotypes, TACO explicitly accounts for the
    effects of polygenic pleiotropy, allowing the GReX effects to be
    dissected from pleiotropy. This feature ensures well-calibrated
    false-positive rates when analyzing highly polygenic traits.
-   TACO requires only standard TWAS summary statistics (marginal effect
    sizes $\hat{\alpha}$ and standard errors $\hat{s}$) as input and
    adjusts for their inflation due to polygenic pleiotropy, producing
    output with well-calibrated $p$ values.
-   TACO only relies on moment conditions, making no assumptions on the
    distribution of GReX effects. This property not only allows TACO to
    accommodate a wide range of genetic architectures, but also leads to
    a closed-form solution, offering computational advantages.

<figure>
<img src="man/figures/fig_overview.png" style="width:95.0%" alt="Overview of TACO" />
</figure>

## Installation

You can install the development version of taco from
[GitHub](https://github.com/JONATHONCHOW/taco) with:

``` r
# install.packages("devtools")
devtools::install_github("JONATHONCHOW/taco")
```

## Command line interface (CLI)

After installing the package, an executable called `taco` is installed.
For usage:

``` bash
taco --help
```

| Option            | Description                                                                            |
|:------------------|:---------------------------------------------------------------------------------------|
| `--gwas1`         | GWAS summary stats for pop1                                                            |
| `--gwas2`         | GWAS summary stats for pop2                                                            |
| `--eqtl1`         | eQTL weights for pop1                                                                  |
| `--eqtl2`         | eQTL weights for pop2                                                                  |
| `--plink-prefix`  | PLINK prefix. Use either a single prefix or a template with `{CHR}` placeholder.       |
| `--map`           | Sample to population map file                                                          |
| `--pop1`          | Population 1 label \[default: `AFR`\]                                                  |
| `--pop2`          | Population 2 label \[default: `EUR`\]                                                  |
| `--chr`           | Chromosomes, e.g. 1-22 or 1,2,5 \[default: `1-22`\]                                    |
| `--minsnp`        | Min SNP per gene \[default: `2`\]                                                      |
| `--cols-gwas1`    | Override GWAS1 cols, e.g. `chr=chr,pos38=pos38,eff=eff,ref=ref,beta=beta,se=se,N=N`    |
| `--cols-gwas2`    | Override GWAS2 cols                                                                    |
| `--cols-eqtl`     | Override eQTL cols, e.g. `chr=chr,pos38=pos38,gene=gene,weight=weight,eff=eff,ref=ref` |
| `--cols-map`      | Override map cols, e.g. `id=id,pop=pop`                                                |
| `--method`        | Parameter estimation: `marginal`\|`joint`\|`both` \[default: `marginal`\]              |
| `--jknife`        | Use jackknife SE inside taco\_esti \[default: `TRUE`\]                                 |
| `--nblocks`       | Jackknife blocks \[default: `200`\]                                                    |
| `--parallel-chr`  | Compute 22 chr in parallel (uses `parallel::mclapply`) \[default: `FALSE`\]            |
| `--ncores`        | Cores for parallel-chr \[default: `2`\]                                                |
| `--use-fast-cor`  | Use fast\_cor for correlation \[default: `TRUE`\]                                      |
| `-o`, `--out`     | Output directory \[default: `taco_cli_out`\]                                           |
| `--prefix`        | Output prefix \[default: `taco`\]                                                      |
| `--log`           | Log file path (default: `<out>/<prefix>.log`)                                          |
| `--save-per-chr`  | Save each chr’s taco\_ld output to `<out>/<prefix>_perchr` \[default: `TRUE`\]         |
| `--save-tsv`      | Save main p-values table as TSV \[default: `TRUE`\]                                    |
| `--seed`          | Random seed for any stochastic steps \[default: `1`\]                                  |
| `--verbose`       | Print log on screen \[default: `TRUE`\]                                                |
| `--keep-matrices` | Keep yhat matrices in final output RDS (may be large) \[default: `FALSE`\]             |
| `--report`        | Render a single analysis report (HTML/PDF) after the run \[default: `FALSE`\]          |
| `--report-format` | Report format: `html`\|`pdf` \[default: `html`\]                                       |
| `--report-file`   | Report output path (default: `<out>/<prefix>_report.<ext>`)                            |
| `--report-pthr`   | Significance threshold used in report summaries (default: `0.05/number_of_genes`)      |
| `--report-topN`   | Top N genes to show per method in report \[default: `50`\]                             |
| `--report-title`  | Report title \[default: `TACO CLI report`\]                                            |
| `--report-open`   | Try to open report after rendering (best-effort) \[default: `FALSE`\]                  |
| `-h`, `--help`    | Show this help message and exit                                                        |

If you get `command not found`, it usually means the installed
executable (`system.file("exec","taco", package = "taco")`) is not on
your `PATH`. You have two easy options:

1.  Run it via `system.file()` (works everywhere):

``` bash
"$(Rscript -e 'cat(system.file("exec","taco", package="taco"))')" --help
```

2.  (Recommended for conda) symlink it into `$CONDA_PREFIX/bin` so you
    can run `taco` directly:

``` bash
ln -sf "$(Rscript -e 'cat(system.file("exec","taco", package="taco"))')" "$CONDA_PREFIX/bin/taco"
chmod +x "$CONDA_PREFIX/bin/taco"
```

## Tutorials and reproducibility

The tutorials for using taco and codes for reproducing the simulation
and real data analysis results presented in our paper are available on
`analysis/` and the tutorial website.

-   [Quick start for
    TACO](https://jonathonchow.github.io/taco/articles/taco.html)
-   [Simulation study under the null and alternative
    hypothesis](https://jonathonchow.github.io/taco/articles/ana1_simu.html)
-   [Application of TACO to the East Asian population with the BBJ
    cohort](https://jonathonchow.github.io/taco/articles/ana2_bbj.html)
-   [Application of TACO to KoGES for replication
    study](https://jonathonchow.github.io/taco/articles/ana3_koges.html)
-   [Application of TACO to improve cell-type-level TWASs in the East
    Asian
    population](https://jonathonchow.github.io/taco/articles/ana4_celltype.html)
-   [Application of TACO to the African
    population](https://jonathonchow.github.io/taco/articles/ana5_afr.html)

## Reference

If you find `TACO` or any of the source code in this repository useful
for your work, please cite:

> TACO: Leveraging Trans-Ancestry Gene Co-Regulation for
> Transcriptome-Wide Association Studies.  
> Rijiang Zhou, Jiashun Xiao, Xianghong Hu, Mingxuan Cai.  
> Submitted, 2025.

## Development

The software is developed and maintained by [Rijiang
Zhou](mailto:rzhouau@connect.ust.hk).

## Contact

Please feel free to contact [Rijiang
Zhou](mailto:rzhouau@connect.ust.hk) and [Mingxuan
Cai](mailto:mingxcai@cityu.edu.hk) if any inquiries.
