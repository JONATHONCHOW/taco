#' Miami Plot (Manhattan Plot with Top and Bottom Panels)
#'
#' @description
#' Creates a Miami plot combining two Manhattan plots (top and bottom).
#' The top plot usually represents one method (e.g., TACO) and the bottom another (e.g., TACO with rho=0).
#'
#' @param ps1 Numeric vector. P-values for the top plot.
#' @param ps2 Numeric vector. P-values for the bottom plot.
#' @param gene_list Data frame containing gene information. Must have columns: `chr`, `pos38`, `gene`.
#' @param methods Vector or list of length 2. Labels for the methods corresponding to ps1 and ps2.
#'   Default is c("TACO", expression("TACO (" * rho\[alpha\] * " = 0)")).
#'   "-log10(P)" will be appended to these labels.
#' @param p_thresh Numeric. Threshold for significance (default: 0.05 / nrow(gene_list)).
#' @param p_min Numeric. Lower threshold for p-values (default: 1e-30).
#'   P-values smaller than this will be clamped to this value.
#' @param plot_title Character. Title of the plot. Default is NULL.
#'
#' @return A ggplot object (patchwork).
#' @examples
#' data <- readRDS(system.file("extdata", "tutorial/output_taco_rfun_results.rds", package = "taco"))
#' idx <- match(data$gene, genemap$gene_id)
#' genelist <- data.frame(
#'   chr = genemap$chr[idx],
#'   pos38 = genemap$start[idx],
#'   gene = genemap$gene_name[idx]
#' )
#' keep <- complete.cases(genelist)
#' genelist <- genelist[keep, ]
#' ps1 <- data$taco[keep]
#' ps2 <- data$grex0[keep]
#'
#' fig <- plot_mh(
#'   ps1 = ps1,
#'   ps2 = ps2,
#'   gene_list = genelist,
#'   methods = c("TACO", expression("TACO (" * rho[alpha] * " = 0)"))
#' )
#' print(fig)
#'
#' @import ggplot2
#' @import patchwork
#' @importFrom rlang .data
#' @importFrom magrittr %>%
#' @importFrom dplyr group_by summarise mutate left_join arrange case_when filter
#' @importFrom ggrepel geom_text_repel
#' @export
plot_mh <- function(ps1, ps2, gene_list,
                    methods = c("TACO", expression("TACO (" * rho[alpha] * " = 0)")),
                    p_thresh = NULL, p_min = 1e-30, plot_title = NULL) {
  # Set default threshold if not provided
  if (is.null(p_thresh)) {
    p_thresh <- 0.05 / nrow(gene_list)
  }

  # Check input lengths
  if (length(ps1) != nrow(gene_list) || length(ps2) != nrow(gene_list)) {
    stop("Length of ps1 and ps2 must match the number of rows in gene_list.")
  }

  # Clamp p-values
  ps1[ps1 < p_min] <- p_min
  ps2[ps2 < p_min] <- p_min

  # Construct labels
  get_label <- function(m) {
    if (is.character(m)) {
      return(paste0(m, " -log10(P)"))
    } else {
      if (is.expression(m)) m <- m[[1]]
      return(bquote(.(m) ~ -log10(P)))
    }
  }

  label_top <- get_label(methods[[1]])
  label_bottom <- get_label(methods[[2]])

  # Prepare data for top plot
  res_top <- data.frame(
    GENE = gene_list$gene,
    CHR = gene_list$chr,
    BP = gene_list$pos38,
    P = ps1
  )

  # Prepare data for bottom plot
  res_bottom <- data.frame(
    GENE = gene_list$gene,
    CHR = gene_list$chr,
    BP = gene_list$pos38,
    P = ps2
  )

  # Calculate maximum y-values to adjust plot heights proportionally
  ymax_top <- max(-log10(res_top$P), na.rm = TRUE)
  ymax_bottom <- max(-log10(res_bottom$P), na.rm = TRUE)

  # Generate panels
  p_top <- manhattan_panel(res_top, mode = "up", y_label = label_top, plot_title = plot_title, p_thresh = p_thresh) +
    theme(
      text = element_text(),
      axis.title = element_text()
    )

  p_bottom <- manhattan_panel(res_bottom, mode = "down", y_label = label_bottom, p_thresh = p_thresh) +
    theme(
      text = element_text(),
      axis.title = element_text()
    )

  # Combine panels
  p_combined <- p_top / p_bottom + plot_layout(heights = c(ymax_top, ymax_bottom))

  return(p_combined)
}

# Manhattan Panel
manhattan_panel <- function(res, p_thresh, mode = "up", y_label = NULL, plot_title = NULL) {
  # Calculate cumulative BP for plotting entire genome
  chr_len <- res %>%
    group_by(.data$CHR) %>%
    summarise(chr_len = max(.data$BP))
  chr_pos <- chr_len %>%
    mutate(total = cumsum(.data$chr_len) - .data$chr_len)
  gene_pos <- res %>%
    left_join(chr_pos, by = "CHR") %>%
    arrange(.data$CHR, .data$BP) %>%
    mutate(BPcum = .data$BP + .data$total)
  # Calculate axis center for chromosome labels
  x_axis <- gene_pos %>%
    group_by(.data$CHR) %>%
    summarise(center = (max(.data$BPcum) + min(.data$BPcum)) / 2)

  # Determine significance threshold (Bonferroni correction)
  threshold <- -log10(p_thresh)

  # Assign colors based on chromosome and significance
  gene_pos <- gene_pos %>%
    mutate(
      col_group = ifelse(-log10(.data$P) > threshold, "high", "low"),
      chr_idx = as.numeric(as.factor(.data$CHR)),
      base_col = ifelse(.data$chr_idx %% 2 == 1, "blue", "orange"),
      plot_col = case_when(
        .data$base_col == "blue" & .data$col_group == "high" ~ "#1E90FF",
        .data$base_col == "blue" & .data$col_group == "low" ~ "#66BFFF",
        .data$base_col == "orange" & .data$col_group == "high" ~ "#FFA500",
        .data$base_col == "orange" & .data$col_group == "low" ~ "#FFBF66"
      )
    )

  # Identify significant genes to highlight
  highlighted_points <- gene_pos %>%
    filter(-log10(.data$P) > threshold)

  # Function to generate base plot
  p <- ggplot(gene_pos, aes(x = .data$BPcum, y = -log10(.data$P))) +
    geom_point(color = gene_pos$plot_col, alpha = 0.9) +
    geom_hline(yintercept = threshold, color = "red", linetype = "dashed") +
    theme_bw() +
    theme(
      legend.position = "none",
      panel.border = element_blank(),
      axis.line.y = element_line(),
      panel.grid.major.x = element_blank(),
      panel.grid.minor.x = element_blank(),
      plot.title = element_text(hjust = 0.5)
    )

  # Add highlighted points if any
  if (nrow(highlighted_points) > 0) {
    p <- p + geom_point(
      data = highlighted_points, aes(x = .data$BPcum, y = -log10(.data$P)),
      shape = 2, color = "red"
    )
  }

  # Customize based on mode (up/down)
  if (mode == "up") {
    p <- p +
      scale_x_continuous(labels = x_axis$CHR, breaks = x_axis$center) +
      scale_y_continuous(expand = c(0, 0), limits = c(-0.4, NA)) +
      labs(y = y_label, title = plot_title) +
      theme(
        axis.line.x = element_line(),
        axis.ticks.x = element_line(),
        axis.text.x = element_text(vjust = -2),
        axis.title.x.bottom = element_blank()
      ) +
      geom_text_repel(data = highlighted_points, aes(x = .data$BPcum, y = -log10(.data$P) + 0.5, label = .data$GENE), color = "black", fontface = "bold", nudge_x = 0, nudge_y = 0.5)
  } else if (mode == "down") {
    p <- p +
      scale_x_continuous(labels = x_axis$CHR, breaks = x_axis$center, sec.axis = dup_axis()) +
      scale_y_reverse(expand = c(0, 0)) +
      labs(x = "Chromosome", y = y_label, title = plot_title) +
      theme(
        axis.line.x = element_line(),
        axis.ticks.x = element_line(),
        axis.title.x = element_blank(),
        axis.text.x.bottom = element_blank(),
        axis.ticks.x.bottom = element_blank(),
        axis.line.x.bottom = element_blank(),
        axis.text.x = element_blank()
      ) +
      geom_text_repel(data = highlighted_points, aes(x = .data$BPcum, y = -log10(.data$P) + 0.5, label = .data$GENE), color = "black", fontface = "bold", nudge_x = 0, nudge_y = -0.5)
  }

  return(p)
}
