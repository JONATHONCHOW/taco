## Helper functions for the ana1_simu vignette.

tacoAna1_darken_color <- function(col, factor = 0.8) {
  rgb_mat <- grDevices::col2rgb(col) / 255
  grDevices::rgb(
    rgb_mat[1, ] * factor,
    rgb_mat[2, ] * factor,
    rgb_mat[3, ] * factor
  )
}

tacoAna1_method_palette <- function() {
  c(
    "#E41A1C", "#377EB8", "#4DAF4A", "#984EA3",
    "#FF7F00", "#A65628", "#F781BF", "#00CED1"
  )
}

tacoAna1_method_labels <- function() {
  c(
    expression("TACO"),
    expression("TACO (" * rho[alpha] * " = 0)"),
    expression("TACO (" * Omega[gamma] * " = 0)"),
    expression("TWAS"),
    expression("Bacon"),
    expression("PrediXcan"),
    expression("LOG-TRAM"),
    expression("MAMA")
  )
}

tacoAna1_summarise_resultnum <- function(resultnum, settings, x_step) {
  methods <- 1:8
  df <- expand.grid(
    method = methods,
    setting = seq_along(settings),
    rep = 1:50
  ) |>
    dplyr::mutate(
      value = as.vector(resultnum[, settings, ][cbind(method, setting, rep)]),
      setting_label = settings[setting]
    )

  df_summary <- df |>
    dplyr::group_by(method, setting) |>
    dplyr::summarise(
      mean_val = mean(value, na.rm = TRUE),
      sd_val = sd(value, na.rm = TRUE),
      .groups = "drop"
    )

  df_summary |>
    dplyr::mutate(
      xpos = (method - 1) * x_step + setting,
      method = factor(method)
    )
}

tacoAna1_line_data <- function(df_summary) {
  common_y <- max(df_summary$mean_val + df_summary$sd_val) * 1.05
  df_summary |>
    dplyr::group_by(method) |>
    dplyr::summarise(
      x_start = min(xpos) - 0.4,
      x_end   = max(xpos) + 0.4,
      y_pos   = common_y,
      x_mid   = mean(range(xpos)),
      .groups = "drop"
    )
}

tacoAna1_plot_type1_error_by_pleiotropy <- function(resultnum) {
  method_colors <- tacoAna1_method_palette()
  method_fills <- grDevices::adjustcolor(method_colors, alpha.f = 0.7)
  method_borders <- grDevices::adjustcolor(method_colors, alpha.f = 1)

  settings <- 1:4
  df_summary <- tacoAna1_summarise_resultnum(resultnum, settings = settings, x_step = 5) |>
    dplyr::mutate(
      label = paste0(round(mean_val * 100, 1), "%")
    )

  line_data <- tacoAna1_line_data(df_summary)

  ggplot2::ggplot(df_summary, ggplot2::aes(x = xpos, y = mean_val, fill = method, color = method)) +
    ggplot2::geom_bar(
      stat = "identity",
      width = 0.9,
      color = tacoAna1_darken_color(method_colors[df_summary$method], 0.8),
      size = 0.4
    ) +
    ggplot2::geom_errorbar(
      ggplot2::aes(ymin = mean_val - sd_val, ymax = mean_val + sd_val),
      width = 0.5, size = 1.5
    ) +
    ggplot2::geom_segment(
      data = line_data,
      ggplot2::aes(x = x_start, xend = x_end, y = y_pos, yend = y_pos, color = method),
      inherit.aes = FALSE, size = 1.5
    ) +
    ggplot2::geom_text(
      data = line_data,
      ggplot2::aes(x = x_mid, y = y_pos * 1.05, color = method),
      label = c(
        "TACO",
        expression("TACO (" * rho[alpha] * " = 0)"),
        expression("TACO (" * Omega[gamma] * " = 0)"),
        "TWAS", "Bacon", "PrediXcan", "LOG-TRAM", "MAMA"
      ),
      inherit.aes = FALSE, fontface = "bold", parse = TRUE, size = 6
    ) +
    ggplot2::scale_fill_manual(values = method_fills) +
    ggplot2::scale_color_manual(values = method_borders) +
    ggplot2::scale_x_continuous(
      breaks = df_summary$xpos,
      labels = rep(c("0.0", "0.2", "0.4", "0.8"), times = 8)
    ) +
    ggplot2::labs(
      x = "Proportion of variance explained by polygenic pleiotropy component",
      y = "Type I error"
    ) +
    ggplot2::theme_classic() +
    ggplot2::theme(
      panel.grid.major.x = ggplot2::element_blank(),
      legend.position = "none",
      text = ggplot2::element_text(size = 20),
      axis.title = ggplot2::element_text(size = 20),
      plot.title = ggplot2::element_blank()
    ) +
    ggplot2::geom_hline(yintercept = 0.05, color = "red", linetype = "dashed", size = 1.5)
}

tacoAna1_plot_power_by_grex_correlation <- function(resultnum) {
  settings <- 27:32
  df_summary <- tacoAna1_summarise_resultnum(resultnum, settings = settings, x_step = 7) |>
    dplyr::mutate(
      setting_label = factor(
        c("a", "b", "c", "d", "e", "f")[setting],
        levels = c("a", "b", "c", "d", "e", "f")
      )
    )

  df_summary_filtered <- df_summary |>
    dplyr::filter(method %in% c(1, 2, 6))

  pd <- ggplot2::position_dodge(width = 0.3)

  method_colors <- c(
    "1" = "#E41A1C", # TACO
    "2" = "#377EB8", # TACO (Cor = 0)
    "6" = "#A65628" # PrediXcan
  )

  ggplot2::ggplot(
    df_summary_filtered,
    ggplot2::aes(
      x = setting_label, y = mean_val,
      group = factor(method), color = factor(method)
    )
  ) +
    ggplot2::geom_line(size = 1.5, position = pd) +
    ggplot2::geom_point(
      size = 4, shape = 21, stroke = 1.2,
      ggplot2::aes(fill = factor(method)),
      color = method_colors[as.character(df_summary_filtered$method)],
      position = pd
    ) +
    ggplot2::geom_errorbar(
      ggplot2::aes(ymin = mean_val - sd_val, ymax = mean_val + sd_val),
      size = 1.5,
      position = pd
    ) +
    ggplot2::scale_color_manual(
      values = method_colors[c("1", "2", "6")],
      labels = c(
        "TACO",
        expression("TACO (" * rho[alpha] * " = 0)"),
        "PrediXcan"
      )
    ) +
    ggplot2::scale_fill_manual(
      values = grDevices::adjustcolor(method_colors[c("1", "2", "6")], alpha.f = 0.7),
      guide = "none"
    ) +
    ggplot2::scale_x_discrete(labels = c("0.0", "0.2", "0.4", "0.6", "0.8", "1.0")) +
    ggplot2::labs(
      x = "Correlation of GReX",
      y = "Statistical power",
      color = "Method"
    ) +
    ggplot2::guides(color = ggplot2::guide_legend(nrow = 4)) +
    ggplot2::theme_classic() +
    ggplot2::theme(
      panel.grid.major.x = ggplot2::element_blank(),
      legend.position = c(0.2, 0.92),
      legend.title = ggplot2::element_blank(),
      text = ggplot2::element_text(size = 20),
      axis.title = ggplot2::element_text(size = 20),
      plot.title = ggplot2::element_blank()
    )
}

tacoAna1_plot_causal_gene_roc_zoom <- function(df_pvals, idx_true, G_total) {
  methods <- c("1", "2", "3", "4", "5", "6", "7", "8")
  n_methods <- dim(df_pvals)[1]
  n_repeats <- dim(df_pvals)[2]
  n_tests <- dim(df_pvals)[3]

  labels <- rep(0, n_tests)
  labels[idx_true] <- 1

  roc_data <- list()
  for (m in 1:n_methods) {
    for (r in 1:n_repeats) {
      pvals <- df_pvals[m, r, ]
      roc_obj <- pROC::roc(labels, -pvals, quiet = TRUE)
      coords_df <- pROC::coords(roc_obj, "all", ret = c("specificity", "sensitivity"))
      roc_data[[length(roc_data) + 1]] <- data.frame(
        Method = methods[m],
        Repeat = r,
        FPR = 1 - coords_df$specificity,
        TPR = coords_df$sensitivity
      )
    }
  }
  roc_df <- dplyr::bind_rows(roc_data)
  roc_summary <- roc_df |>
    dplyr::group_by(Method, FPR) |>
    dplyr::summarise(
      meanTPR = mean(TPR),
      lowerTPR = stats::quantile(TPR, 0.025),
      upperTPR = stats::quantile(TPR, 0.985),
      .groups = "drop"
    )
  roc_summary_zoom <- roc_summary |>
    dplyr::filter(FPR >= 0 & FPR <= 0.025)

  roc_summary_zoom$Method <- factor(roc_summary_zoom$Method, levels = as.character(1:8))
  method_labels <- tacoAna1_method_labels()

  ggplot2::ggplot(roc_summary_zoom, ggplot2::aes(x = FPR, y = meanTPR, color = Method, fill = Method)) +
    ggplot2::geom_line(size = 1.5) +
    ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray") +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = lowerTPR, ymax = upperTPR), alpha = 0.1, color = NA) +
    ggplot2::theme_classic(base_size = 14) +
    ggplot2::labs(
      title = "Average ROC (FPR 0-0.025)",
      x = "False positive rate (0-0.025)",
      y = "True positive rate"
    ) +
    ggplot2::scale_color_manual(values = tacoAna1_method_palette(), labels = method_labels) +
    ggplot2::scale_fill_manual(values = tacoAna1_method_palette(), labels = method_labels) +
    ggplot2::guides(color = ggplot2::guide_legend(nrow = 9)) +
    ggplot2::theme(
      legend.position = c(0.18, 0.84),
      legend.box = "horizontal",
      legend.title = ggplot2::element_blank(),
      text = ggplot2::element_text(size = 20),
      axis.title = ggplot2::element_text(size = 20),
      plot.title = ggplot2::element_blank()
    )
}

tacoAna1_plot_causal_gene_auc_bar <- function(df_pvals, idx_true) {
  methods <- c("1", "2", "3", "4", "5", "6", "7", "8")
  n_methods <- dim(df_pvals)[1]
  n_repeats <- dim(df_pvals)[2]
  n_tests <- dim(df_pvals)[3]

  labels <- rep(0, n_tests)
  labels[idx_true] <- 1

  roc_data <- list()
  auc_data <- list()
  for (m in 1:n_methods) {
    for (r in 1:n_repeats) {
      pvals <- df_pvals[m, r, ]
      roc_obj <- pROC::roc(labels, -pvals, quiet = TRUE)

      coords_df <- pROC::coords(roc_obj, "all", ret = c("specificity", "sensitivity"))
      roc_data[[length(roc_data) + 1]] <- data.frame(
        Method = methods[m],
        Repeat = r,
        FPR = 1 - coords_df$specificity,
        TPR = coords_df$sensitivity
      )

      auc_val <- as.numeric(
        pROC::auc(
          roc_obj,
          partial.auc = c(1 - 0.025, 1 - 0),
          partial.auc.focus = "specificity",
          partial.auc.correct = FALSE
        )
      )
      auc_data[[length(auc_data) + 1]] <- data.frame(
        Method = methods[m],
        Repeat = r,
        PartialAUC = auc_val
      )
    }
  }

  auc_df <- dplyr::bind_rows(auc_data)
  auc_summary <- auc_df |>
    dplyr::group_by(Method) |>
    dplyr::summarise(
      meanAUC = mean(PartialAUC, na.rm = TRUE),
      sdAUC = stats::sd(PartialAUC, na.rm = TRUE),
      .groups = "drop"
    )

  method_colors <- tacoAna1_method_palette()
  method_fills <- grDevices::adjustcolor(method_colors, alpha.f = 0.7)
  method_borders <- grDevices::adjustcolor(method_colors, alpha.f = 1)
  method_labels <- tacoAna1_method_labels()

  ggplot2::ggplot(auc_summary, ggplot2::aes(x = Method, y = meanAUC, fill = Method, color = Method)) +
    ggplot2::geom_col(width = 0.9, size = 0.4) +
    ggplot2::geom_errorbar(
      ggplot2::aes(ymin = meanAUC - sdAUC, ymax = meanAUC + sdAUC),
      width = 0.5, size = 1.5
    ) +
    ggplot2::geom_text(
      ggplot2::aes(label = paste0(round(meanAUC * 40 * 100, 1), "%")),
      vjust = -0.5,
      size = 4
    ) +
    ggplot2::scale_fill_manual(values = method_fills) +
    ggplot2::scale_color_manual(values = method_borders) +
    ggplot2::scale_x_discrete(labels = method_labels) +
    ggplot2::theme_classic(base_size = 14) +
    ggplot2::labs(
      title = "Partial AUC (FPR 0-0.025)",
      x = "Methods",
      y = "Partial area under the curve (FPR 0-0.025)"
    ) +
    ggplot2::theme(
      legend.position = "none",
      axis.text.x = ggplot2::element_text(angle = 30, hjust = 1),
      text = ggplot2::element_text(size = 20),
      axis.title = ggplot2::element_text(size = 20),
      legend.title = ggplot2::element_text(size = 12),
      legend.text = ggplot2::element_text(size = 10),
      plot.title = ggplot2::element_blank()
    )
}
