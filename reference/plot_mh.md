# Miami Plot (Manhattan Plot with Top and Bottom Panels)

Creates a Miami plot combining two Manhattan plots (top and bottom). The
top plot usually represents one method (e.g., TACO) and the bottom
another (e.g., TACO with rho=0).

## Usage

``` r
plot_mh(
  ps1,
  ps2,
  gene_list,
  methods = c("TACO", expression("TACO (" * rho[alpha] * " = 0)")),
  p_thresh = NULL,
  p_min = 1e-30,
  plot_title = NULL
)
```

## Arguments

- ps1:

  Numeric vector. P-values for the top plot.

- ps2:

  Numeric vector. P-values for the bottom plot.

- gene_list:

  Data frame containing gene information. Must have columns: `chr`,
  `pos38`, `gene`.

- methods:

  Vector or list of length 2. Labels for the methods corresponding to
  ps1 and ps2. Default is c("TACO", expression("TACO (" \* rho\[alpha\]
  \* " = 0)")). "-log10(P)" will be appended to these labels.

- p_thresh:

  Numeric. Threshold for significance (default: 0.05 / nrow(gene_list)).

- p_min:

  Numeric. Lower threshold for p-values (default: 1e-30). P-values
  smaller than this will be clamped to this value.

- plot_title:

  Character. Title of the plot. Default is NULL.

## Value

A ggplot object (patchwork).

## Examples

``` r
data <- readRDS(system.file("extdata", "afr/afr_height_results.RDS", package = "taco"))
idx <- match(data$gene, genemap$gene_id)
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
