# Plot Scatter Plot Comparing Two Sets of P-values

Creates a scatter plot comparing two sets of p-values (ps1 and ps2) on a
negative log scale. Points below a specified threshold are highlighted.

## Usage

``` r
plot_scat(
  ps1,
  ps2,
  gene,
  methods = c("TACO", expression("TACO (" * rho[alpha] * " = 0)")),
  p_thresh = NULL,
  p_min = 1e-30,
  plot_title = NULL
)
```

## Arguments

- ps1:

  Numeric vector. First set of p-values (e.g., from method 1, plotted on
  y-axis).

- ps2:

  Numeric vector. Second set of p-values (e.g., from method 2, plotted
  on x-axis).

- gene:

  Character vector. Gene names corresponding to the p-values.

- methods:

  Vector of length 2 (character or expression). Labels for ps1 and ps2.
  The first element corresponds to ps1 (y-axis) and the second to ps2
  (x-axis). Default is c("TACO", expression("TACO (" \* rho\[alpha\] \*
  " = 0)")).

- p_thresh:

  Numeric. Threshold for highlighting significant points. Default is
  NULL (0.05 / length(gene)).

- p_min:

  Numeric. Lower threshold for p-values (default: 1e-30). P-values
  smaller than this will be clamped to this value.

- plot_title:

  Character. Title of the plot. Default is NULL.

## Value

A ggplot object.

## Examples

``` r
data <- readRDS(system.file("extdata", "afr/afr_height_results.RDS", package = "taco"))
idx <- match(data$gene, genemap$gene_id)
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
