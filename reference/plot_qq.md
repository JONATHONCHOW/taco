# Create a QQ-plot for P-values

Generates a QQ-plot for one or multiple sets of p-values using ggplot2.
It compares the theoretical p-values (uniform distribution) against the
observed p-values.

## Usage

``` r
plot_qq(
  ps_list,
  methods = NULL,
  ci = 0.95,
  p_min = 1e-30,
  breakpoint = 0.01,
  p_thresh = NULL,
  plot_title = NULL,
  plot_colors = NULL
)
```

## Arguments

- ps_list:

  A list of numeric vectors containing p-values. If the list is named,
  the names are used as method labels.

- methods:

  (Optional) A character vector of method identifiers. If provided, it
  overrides the names of `ps_list`. Used for internal data grouping.

- ci:

  Numeric. Confidence interval level (default: 0.95).

- p_min:

  Numeric. Lower threshold for p-values to display (default: 1e-30).
  P-values smaller than this will be clamped to this value.

- breakpoint:

  Numeric. P-value threshold to switch between points and lines
  (default: 1e-2). Points are used for expected p-values \< breakpoint
  (rarer events), lines for \>= breakpoint.

- p_thresh:

  Numeric. Threshold for highlighting significance (default: 0.05 /
  n_tests).

- plot_title:

  String (optional). Title of the plot.

- plot_colors:

  Vector of colors for the methods. If NULL, default colors are used.

## Value

A ggplot object.

## Examples

``` r
data <- readRDS(system.file("extdata", "afr/afr_height_results.RDS", package = "taco"))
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
