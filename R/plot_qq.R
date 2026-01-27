#' Create a QQ-plot for P-values
#'
#' Generates a QQ-plot for one or multiple sets of p-values using ggplot2.
#' It compares the theoretical p-values (uniform distribution) against the observed p-values.
#'
#' @param ps_list A list of numeric vectors containing p-values.
#'   If the list is named, the names are used as method labels.
#' @param methods (Optional) A character vector of method identifiers.
#'   If provided, it overrides the names of `ps_list`. Used for internal data grouping.
#' @param ci Numeric. Confidence interval level (default: 0.95).
#' @param p_min Numeric. Lower threshold for p-values to display (default: 1e-30).
#'   P-values smaller than this will be clamped to this value.
#' @param breakpoint Numeric. P-value threshold to switch between points and lines (default: 1e-2).
#'   Points are used for expected p-values < breakpoint (rarer events), lines for >= breakpoint.
#' @param p_thresh Numeric. Threshold for highlighting significance (default: 0.05 / n_tests).
#' @param plot_title String (optional). Title of the plot.
#' @param plot_colors Vector of colors for the methods. If NULL, default colors are used.
#'
#' @return A ggplot object.
#'
#' @examples
#' data <- readRDS(system.file("extdata", "tutorial/output_taco_rfun_results.rds", package = "taco"))
#' pslist <- list(
#'   data$taco[is.finite(data$taco)],
#'   data$grex0[is.finite(data$grex0)],
#'   data$alt0[is.finite(data$alt0)],
#'   data$twas[is.finite(data$twas)]
#' )
#' fig <- plot_qq(
#'   ps_list = pslist,
#'   methods = c(
#'     "TACO",
#'     expression("TACO (" * rho[alpha] * " = 0)"),
#'     expression("TACO (" * Omega[gamma] * " = 0)"),
#'     "TWAS"
#'   ),
#'   plot_colors = c("#FF7F00", "#377EB8", "#F781BF", "#4DAF4A")
#' )
#' print(fig)
#'
#' @import ggplot2
#' @import dplyr
#' @importFrom magrittr %>%
#' @importFrom rlang .data
#' @importFrom stats ppoints qbeta
#' @importFrom scales trans_new log_breaks
#' @export
plot_qq <- function(ps_list,
                    methods = NULL,
                    ci = 0.95,
                    p_min = 1e-30,
                    breakpoint = 1e-2,
                    p_thresh = NULL,
                    plot_title = NULL,
                    plot_colors = NULL) {
  # Ensure inputs are correct
  if (!is.list(ps_list)) {
    stop("ps_list must be a list of numeric vectors (p-values).")
  }

  # Set default threshold if not provided
  if (is.null(p_thresh)) {
    mean_length <- mean(sapply(ps_list, length))
    p_thresh <- 0.05 / mean_length
  }

  # Determine method names
  if (is.null(methods)) {
    if (!is.null(names(ps_list))) {
      methods <- names(ps_list)
    } else {
      methods <- paste0("Method ", seq_along(ps_list))
    }
  }

  if (length(methods) != length(ps_list)) {
    warning("Length of 'methods' does not match length of 'ps_list'. Using generated names.")
    methods <- paste0("Method ", seq_along(ps_list))
  }

  # Safely convert methods IDs to strings for dataframe construction
  # This handling protects against 'methods' containing expressions which crash data.frame
  method_ids <- as.character(methods)

  # Prepare data
  df_list <- lapply(seq_along(ps_list), function(i) {
    vals <- ps_list[[i]]

    if (length(vals) == 0) {
      return(NULL)
    }
    data.frame(pvalue = vals, method = method_ids[i], stringsAsFactors = FALSE)
  })

  df_NTC <- do.call(rbind, df_list)

  if (is.null(df_NTC) || nrow(df_NTC) == 0) {
    stop("No data provided in ps_list.")
  }

  # Factorize methods to preserve order
  unique_ids <- unique(method_ids)
  df_NTC$method <- factor(df_NTC$method, levels = unique_ids)
  df_NTC <- df_NTC[order(df_NTC$method), ]

  # Calculate expected p-values and confidence intervals
  df <- df_NTC %>%
    group_by(.data$method) %>%
    arrange(.data$pvalue) %>% # Ensure sorted by pvalue for proper plotting
    mutate(
      n = n(),
      r = row_number(.data$pvalue),
      expected = ppoints(.data$n)[.data$r],
      clower = qbeta(p = (1 - ci) / 2, shape1 = .data$r, shape2 = .data$n + 1 - .data$r),
      cupper = qbeta(p = (1 + ci) / 2, shape1 = .data$r, shape2 = .data$n + 1 - .data$r)
    ) %>%
    ungroup()

  # Logic to show CI ribbon for the 'main' method (largest sample size) or consistent with previous logic
  # Find method with largest 'r' (max sample size)
  max_n_method <- df$method[which.max(df$n)]

  df <- df %>%
    mutate(
      clower = ifelse(.data$method == max_n_method, .data$clower, NA),
      cupper = ifelse(.data$method == max_n_method, .data$cupper, NA),
      pvalue = ifelse(.data$pvalue < p_min, p_min, .data$pvalue)
    )

  # Default colors if not provided
  if (is.null(plot_colors)) {
    plot_colors <- c("#E41A1C", "#377EB8", "#4DAF4A", "#984EA3", "#FF7F00", "#A65628", "#F781BF", "#00CED1")
  }
  # Extend colors if necessary
  if (length(plot_colors) < length(methods)) {
    plot_colors <- rep(plot_colors, length.out = length(methods))
  }

  # Plot
  p <- ggplot(df, aes(x = .data$expected, y = .data$pvalue, group = .data$method)) +
    # CI Ribbon
    geom_ribbon(
      data = filter(df, !is.na(.data$clower)),
      aes(ymin = .data$clower, ymax = .data$cupper),
      alpha = 0.2
    ) +
    # Points for rarefied/low p-values
    geom_point(
      data = filter(df, .data$expected < breakpoint),
      aes(color = .data$method),
      alpha = 0.75
    ) +
    # Lines for dense/high p-values
    geom_line(
      data = filter(df, .data$expected >= breakpoint),
      aes(color = .data$method),
      alpha = 0.75
    ) +
    geom_abline(intercept = 0, slope = 1) +
    geom_hline(yintercept = p_thresh, color = "red", linetype = "dashed") +
    scale_colour_manual(
      values = plot_colors,
      name = "Method",
      labels = methods # Use original methods (potentially expressions) for labels
    ) +
    scale_x_continuous(
      trans = revlog_trans(base = 10)
    ) +
    scale_y_continuous(trans = revlog_trans(base = 10)) +
    xlab(expression(paste("Theoretical p-value"))) +
    ylab(expression(paste("Experimental p-value"))) +
    ggtitle(plot_title) +
    theme_bw() +
    theme(
      legend.position = c(0.23, 0.88),
      legend.background = element_rect(fill = "transparent", colour = NA),
      legend.title = element_blank(),
      panel.grid = element_blank(),
      strip.background = element_blank(),
      panel.border = element_blank(),
      axis.line = element_line(),
      plot.title = element_text(hjust = 0.5)
    ) +
    guides(colour = guide_legend(override.aes = list(alpha = 1)))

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
