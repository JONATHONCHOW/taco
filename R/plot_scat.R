#' Plot Scatter Plot Comparing Two Sets of P-values
#'
#' @description
#' Creates a scatter plot comparing two sets of p-values (ps1 and ps2) on a negative log scale.
#' Points below a specified threshold are highlighted.
#'
#' @param ps1 Numeric vector. First set of p-values (e.g., from method 1, plotted on y-axis).
#' @param ps2 Numeric vector. Second set of p-values (e.g., from method 2, plotted on x-axis).
#' @param gene Character vector. Gene names corresponding to the p-values.
#' @param methods Vector of length 2 (character or expression). Labels for ps1 and ps2.
#'   The first element corresponds to ps1 (y-axis) and the second to ps2 (x-axis).
#'   Default is c("TACO", expression("TACO (" * rho\[alpha\] * " = 0)")).
#' @param p_thresh Numeric. Threshold for highlighting significant points. Default is NULL (0.05 / length(gene)).
#' @param p_min Numeric. Lower threshold for p-values (default: 1e-30).
#'   P-values smaller than this will be clamped to this value.
#' @param plot_title Character. Title of the plot. Default is NULL.
#'
#' @return A ggplot object.
#'
#' @examples
#' data <- readRDS(system.file("extdata", "tutorial/output_taco_rfun_results.rds", package = "taco"))
#' idx <- match(data$gene, genemap$gene_id)
#' gene_names <- genemap$gene_name[idx]
#'
#' keep <- !is.na(gene_names)
#' gene_names <- gene_names[keep]
#' ps1 <- data$taco[keep]
#' ps2 <- data$grex0[keep]
#'
#' fig <- plot_scat(
#'   ps1 = ps1,
#'   ps2 = ps2,
#'   gene = gene_names,
#'   methods = c("TACO", expression("TACO (" * rho[alpha] * " = 0)"))
#' )
#' print(fig)
#'
#' @import ggplot2
#' @importFrom dplyr mutate
#' @importFrom magrittr %>%
#' @importFrom rlang .data
#' @importFrom ggrepel geom_text_repel
#' @importFrom scales trans_new log_breaks
#' @export
plot_scat <- function(ps1, ps2, gene,
                      methods = c("TACO", expression("TACO (" * rho[alpha] * " = 0)")),
                      p_thresh = NULL, p_min = 1e-30, plot_title = NULL) {
  # Set default threshold if not provided
  if (is.null(p_thresh)) {
    p_thresh <- 0.05 / length(gene)
  }

  # Clamp p-values
  ps1[ps1 < p_min] <- p_min
  ps2[ps2 < p_min] <- p_min

  # Prepare data frame and remove missing values
  # Including missing check to avoid warnings in ggplot
  df <- data.frame(gmm = ps1, grex0 = ps2, gene = gene) %>%
    mutate(
      color_label = ifelse(.data$gmm < p_thresh | .data$grex0 < p_thresh, "Below Threshold", "Above Threshold"),
      shape_label = ifelse(.data$gmm < p_thresh | .data$grex0 < p_thresh, 16, 16)
    )

  # Create the scatter plot
  p <- ggplot(df, aes(x = .data$grex0, y = .data$gmm, color = .data$color_label, shape = .data$shape_label)) +
    # General points
    geom_point(aes(color = .data$color_label), alpha = 0.3) +

    # Highlighted points (significant)
    geom_point(
      data = df[df$color_label == "Below Threshold", ], aes(x = .data$grex0, y = .data$gmm),
      shape = 2, color = "red"
    ) +

    # Labels for highlighted genes
    geom_text_repel(
      data = df[df$color_label == "Below Threshold", ], aes(label = .data$gene),
      color = "black", fontface = "bold"
    ) +

    # Diagonal reference line
    geom_abline(intercept = 0, slope = 1) +

    # Dashed rectangle for significance region
    geom_rect(aes(xmin = p_thresh, xmax = max(.data$grex0, na.rm = TRUE), ymin = p_thresh, ymax = max(.data$gmm, na.rm = TRUE)),
      fill = "transparent", color = "red", linetype = "dashed"
    ) +

    # Scales and styling
    scale_x_continuous(trans = revlog_trans(base = 10)) +
    scale_y_continuous(trans = revlog_trans(base = 10)) +
    scale_color_manual(values = c("Below Threshold" = "#0088FF", "Above Threshold" = "#66CCFF")) +
    scale_shape_identity() +
    xlab(methods[[2]]) +
    ylab(methods[[1]]) +
    ggtitle(plot_title) +
    theme_bw() +
    theme(
      legend.position = "none",
      legend.background = element_rect(fill = "transparent", colour = NA),
      legend.title = element_blank(),
      panel.grid = element_blank(),
      strip.background = element_blank(),
      panel.border = element_blank(),
      axis.line = element_line(),
      plot.title = element_text(hjust = 0.5)
    ) +
    guides(colour = guide_legend(override.aes = list(alpha = 1))) +
    coord_fixed()

  return(p)
}

# Reverse log transformation for ggplot2 scales
revlog_trans <- function(base = exp(1)) {
  trans <- function(x) {
    -log(x, base)
  }
  inv <- function(x) {
    base^(-x)
  }
  trans_new(
    name = paste("revlog-", base, sep = ""),
    transform = trans,
    inverse = inv,
    breaks = log_breaks(base = base),
    domain = c(1e-100, Inf)
  )
}
