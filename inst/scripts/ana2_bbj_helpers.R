## Helper functions for the ana2_bbj vignette.

tacoAna2_bbj_require_pkgs <- function(pkgs) {
  miss <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(miss) > 0) {
    stop(
      "Missing required packages for this vignette: ",
      paste(miss, collapse = ", "),
      call. = FALSE
    )
  }
}

tacoAna2_mix_col <- function(col, bg = "#FFFFFF", p = 0.3) {
  col_rgb <- grDevices::col2rgb(col) / 255
  bg_rgb <- grDevices::col2rgb(bg) / 255
  out <- (1 - p) * col_rgb + p * bg_rgb
  grDevices::rgb(out[1, ], out[2, ], out[3, ], maxColorValue = 1)
}

tacoAna2_lighten <- function(col, p = 0.3) tacoAna2_mix_col(col, "#FFFFFF", p)
tacoAna2_darken <- function(col, p = 0.2) tacoAna2_mix_col(col, "#000000", p)

tacoAna2_assert_plot_data <- function(bbj_plot_data) {
  if (!is.list(bbj_plot_data)) {
    stop("`bbj_plot_data` must be a list loaded from ana2_bbj_plot_data.rds", call. = FALSE)
  }
  # Allow placeholders (NULL fields) during development; panel functions will
  # emit actionable errors when required pieces are missing.
}

# Panel E helper: grouped bar/line chart by trait category.
tacoAna2_bar_plot_genenum_by_type <- function(bbj_plot_data,
                                              dataset = "eas_bbj",
                                              type_order = c("Metabolic", "Blood", "Liver-Kidney", "Others"),
                                              type_colors = c(
                                                "Metabolic" = "#377EB8",
                                                "Blood" = "#E41A1C",
                                                "Liver-Kidney" = "#984EA3",
                                                "Others" = "#4DAF4A"
                                              )) {
  tacoAna2_bbj_require_pkgs(c("ggplot2"))
  tacoAna2_assert_plot_data(bbj_plot_data)

  sum_dat <- bbj_plot_data$sum_dat
  dat_in <- bbj_plot_data[[paste0(dataset, "_dat")]]
  if (is.null(dat_in)) stop("Missing bbj_plot_data$", dataset, "_dat", call. = FALSE)

  id <- which(sum_dat[[dataset]] == "T")
  map_df <- data.frame(
    trait = bbj_plot_data$pheno_name,
    pheno_type = bbj_plot_data$pheno_type,
    stringsAsFactors = FALSE
  )

  base_df <- data.frame(
    trait = sum_dat$pheno_name[id],
    grex0 = as.numeric(dat_in$grex0[id]),
    gmm = as.numeric(dat_in$gmm[id]),
    stringsAsFactors = FALSE
  )
  base_df <- merge(base_df, map_df, by = "trait", all.x = TRUE, sort = FALSE)
  base_df$pheno_type[is.na(base_df$pheno_type)] <- "Others"

  type_present <- intersect(type_order, unique(base_df$pheno_type))
  type_order_final <- c(type_present, setdiff(unique(base_df$pheno_type), type_present))

  parts <- lapply(type_order_final, function(tp) {
    sub <- base_df[base_df$pheno_type == tp, ]
    if (nrow(sub) == 0) {
      return(NULL)
    }
    sub <- sub[order(-sub$gmm), ]
    inc <- pmax(sub$gmm - sub$grex0, 0)
    data.frame(
      x_id = rep(paste(sub$trait, tp, sep = "|||"), 2),
      trait = rep(sub$trait, 2),
      pheno_type = tp,
      methods = rep(c("grex0", "gmm"), each = nrow(sub)),
      value = c(sub$grex0, inc),
      linevalue = c(sub$grex0, sub$gmm),
      stringsAsFactors = FALSE
    )
  })
  parts <- Filter(Negate(is.null), parts)
  if (length(parts) == 0) stop("No traits available for dataset=", dataset, call. = FALSE)

  gaps <- paste0(".gap", seq_len(length(parts) - 1))
  x_levels <- unlist(lapply(seq_along(parts), function(i) {
    ids <- unique(parts[[i]]$x_id)
    if (i < length(parts)) c(ids, gaps[i]) else ids
  }))
  dat <- do.call(rbind, parts)
  dat$methods <- factor(dat$methods, levels = c("gmm", "grex0"))
  dat$x_id <- factor(dat$x_id, levels = x_levels)

  line_data <- stats::aggregate(linevalue ~ x_id + trait + pheno_type + methods, dat, sum)

  x_lab_fun <- function(lv) {
    ifelse(grepl("^\\.gap", lv), "", sub("\\|\\|\\|.*$", "", lv))
  }

  lvl <- levels(dat$x_id)
  type_bounds <- lapply(seq_along(parts), function(i) {
    ids <- unique(parts[[i]]$x_id)
    rng <- which(lvl %in% ids)
    data.frame(
      pheno_type = unique(parts[[i]]$pheno_type),
      xmin = min(rng) - 0.4,
      xmax = max(rng) + 0.4
    )
  })
  type_bounds <- do.call(rbind, type_bounds)

  all_types <- unique(c(names(type_colors), type_order_final))
  if (!all(all_types %in% names(type_colors))) {
    missing <- setdiff(all_types, names(type_colors))
    type_colors <- c(type_colors, stats::setNames(rep("#7f7f7f", length(missing)), missing))
  }
  shade_df <- expand.grid(
    pheno_type = unique(type_order_final),
    methods = c("gmm", "grex0"),
    stringsAsFactors = FALSE
  )
  shade_df$key <- paste(shade_df$pheno_type, shade_df$methods, sep = "_")
  shade_df$color <- mapply(function(tp, m) {
    base_col <- type_colors[[tp]]
    if (m == "gmm") tacoAna2_lighten(base_col, 0.35) else tacoAna2_darken(base_col, 0.22)
  }, shade_df$pheno_type, shade_df$methods)
  shade_map <- stats::setNames(shade_df$color, shade_df$key)

  p <- ggplot2::ggplot(dat, ggplot2::aes(
    x = x_id, y = value,
    fill = interaction(pheno_type, methods, sep = "_"),
    color = interaction(pheno_type, methods, sep = "_")
  )) +
    ggplot2::geom_bar(stat = "identity", alpha = 0.7) +
    ggplot2::geom_line(
      data = line_data,
      ggplot2::aes(
        y = linevalue,
        group = interaction(pheno_type, methods, sep = "_"),
        linetype = methods
      ),
      size = 1.5
    ) +
    ggplot2::geom_point(
      data = line_data,
      ggplot2::aes(y = linevalue, shape = methods),
      size = 4
    ) +
    ggplot2::scale_fill_manual(values = shade_map, guide = "none") +
    ggplot2::scale_color_manual(values = shade_map, guide = "none") +
    ggplot2::scale_linetype_manual(
      name = "Method",
      values = c(gmm = "solid", grex0 = "dashed"),
      labels = c("TACO", expression("TACO (" * rho[alpha] * " = 0)"))
    ) +
    ggplot2::scale_shape_manual(
      name = "Method",
      values = c(gmm = 16, grex0 = 17),
      labels = c("TACO", expression("TACO (" * rho[alpha] * " = 0)"))
    ) +
    ggplot2::scale_x_discrete(labels = x_lab_fun, drop = FALSE) +
    ggplot2::labs(x = "Traits", y = "Number of significant genes") +
    ggplot2::theme_classic() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))

  y_top <- max(line_data$linevalue, na.rm = TRUE) * 1.06
  for (i in seq_len(nrow(type_bounds))) {
    tp <- type_bounds$pheno_type[i]
    col <- if (tp %in% names(type_colors)) type_colors[[tp]] else "black"
    p <- p +
      ggplot2::annotate(
        "segment",
        x = type_bounds$xmin[i], xend = type_bounds$xmax[i],
        y = y_top, yend = y_top,
        colour = col, size = 1.5
      ) +
      ggplot2::annotate(
        "text",
        x = mean(c(type_bounds$xmin[i], type_bounds$xmax[i])),
        y = y_top * 1.05,
        label = tp, colour = col, size = 6
      )
  }
  p
}

tacoAna2_bbj_plot_gene_pvalue_scatter <- function(bbj_plot_data) {
  tacoAna2_bbj_require_pkgs(c("ggplot2", "ggrepel", "scales", "dplyr", "cowplot", "stringr")) # Added dependencies
  tacoAna2_assert_plot_data(bbj_plot_data)
  if (!is.null(bbj_plot_data$panelA)) {
    return(bbj_plot_data$panelA)
  }

  results <- bbj_plot_data$results
  G <- bbj_plot_data$G
  gmm_twas <- bbj_plot_data$gmm_twas
  grex0_twas <- bbj_plot_data$grex0_twas

  revlog_trans <- function(base = exp(1)) {
    trans <- function(x) -log(x, base)
    inv <- function(x) base^(-x)
    scales::trans_new(
      name = paste("revlog-", base, sep = ""),
      transform = trans,
      inverse = inv,
      breaks = scales::log_breaks(base = base),
      domain = c(1e-100, Inf)
    )
  }

  gg_qqplot_compare <- function(ps1, ps2, gene, new, p_thresh = 1e-10, plot_title = NULL) {
    df <- data.frame(gmm = ps1, grex0 = ps2, gene = gene, new = new) |>
      dplyr::mutate(
        color_label = ifelse(gmm < p_thresh | grex0 < p_thresh, "Below Threshold", "Above Threshold"),
        shape_label = ifelse(gmm < p_thresh | grex0 < p_thresh, 16, 16),
        alpha_label = ifelse(gmm < p_thresh | grex0 < p_thresh, 1, 0.5)
      )

    df <- df |>
      dplyr::mutate(sig_level = dplyr::case_when(
        gmm < p_thresh | grex0 < p_thresh ~ "high",
        -log10(pmin(gmm, grex0)) > -log10(p_thresh) - 1 ~ "near_high",
        -log10(pmin(gmm, grex0)) > -log10(p_thresh) - 2 ~ "mid",
        -log10(pmin(gmm, grex0)) > -log10(p_thresh) - 3 ~ "near_low",
        TRUE ~ "low"
      )) |>
      dplyr::filter(
        sig_level == "high" |
          (sig_level == "near_high" & stats::runif(dplyr::n()) < 0.8) |
          (sig_level == "mid" & stats::runif(dplyr::n()) < 0.4) |
          (sig_level == "near_low" & stats::runif(dplyr::n()) < 0.2) |
          (sig_level == "low" & stats::runif(dplyr::n()) < 0.05)
      )

    # STRICT Reference Logic
    label_points <- df[df$gene %in% c("LPL", "GATM") & df$new == "T", ][c(1, 4), ]
    label_points$label <- c("LPL-HDL", "GATM-Creatinine")

    p_val <- ggplot2::ggplot(df, ggplot2::aes(x = grex0, y = gmm, color = color_label, shape = shape_label)) +
      ggplot2::geom_point(ggplot2::aes(color = color_label), alpha = df$alpha_label, size = 4) +
      ggplot2::geom_point(
        data = df[df$new == "T", ], ggplot2::aes(x = grex0, y = gmm),
        shape = 17, color = "red", size = 4
      ) +
      ggplot2::geom_abline(intercept = 0, slope = 1) +
      ggplot2::geom_rect(
        ggplot2::aes(xmin = p_thresh, xmax = max(df$grex0), ymin = p_thresh, ymax = max(df$gmm)),
        fill = "transparent", color = "red", linetype = "dashed", size = 1.5
      ) +
      ggplot2::scale_x_continuous(trans = revlog_trans(base = 10)) +
      ggplot2::scale_y_continuous(trans = revlog_trans(base = 10)) +
      ggplot2::scale_color_manual(values = c("Below Threshold" = "#0088FF", "Above Threshold" = "#66CCFF")) +
      ggplot2::scale_shape_identity() +
      ggplot2::xlab(expression("TACO (" * rho[alpha] * " = 0)")) +
      ggplot2::ylab("TACO") +
      ggplot2::ggtitle(plot_title) +
      ggplot2::theme_bw() +
      ggplot2::theme(
        legend.position = "none",
        legend.background = ggplot2::element_rect(fill = "transparent", colour = NA),
        legend.title = ggplot2::element_blank(),
        panel.grid = ggplot2::element_blank(),
        strip.background = ggplot2::element_blank(),
        panel.border = ggplot2::element_blank(),
        axis.line = ggplot2::element_line(),
        plot.title = ggplot2::element_text(hjust = 0.5)
      ) +
      ggplot2::guides(colour = ggplot2::guide_legend(override.aes = list(alpha = 1))) +
      ggplot2::coord_fixed() +
      ggplot2::geom_point(
        data = label_points,
        ggplot2::aes(x = grex0, y = gmm),
        shape = 24, fill = "yellow", color = "red", size = 4, stroke = 2, inherit.aes = FALSE
      ) +
      ggrepel::geom_label_repel(
        data = label_points,
        ggplot2::aes(x = grex0, y = gmm, label = label),
        nudge_x = 0, nudge_y = 2,
        color = "black", size = 6, fontface = "bold",
        segment.color = "grey40", segment.size = 0.4,
        inherit.aes = FALSE
      )
    return(p_val)
  }

  gg_qqplot_compare(
    gmm_twas$P,
    grex0_twas$P,
    results$gene,
    results$new_discovery,
    p_thresh = 0.05 / G
  ) +
    ggplot2::theme(text = ggplot2::element_text(size = 20), axis.title = ggplot2::element_text(size = 20))
}

tacoAna2_bbj_plot_manhattan_compare_gmm_vs_grex0 <- function(bbj_plot_data) {
  tacoAna2_bbj_require_pkgs(c("ggplot2", "patchwork", "cowplot", "dplyr", "ggrepel"))
  tacoAna2_assert_plot_data(bbj_plot_data)
  if (!is.null(bbj_plot_data$panelB)) {
    return(bbj_plot_data$panelB)
  }

  # Exact Fig F port (Manhattan top/down stacked) - Rewritten from fig_bbj_update.Rmd
  if (is.null(bbj_plot_data$gmm_twas) || is.null(bbj_plot_data$grex0_twas) || is.null(bbj_plot_data$G)) {
    stop("Need `gmm_twas`, `grex0_twas`, and `G` in bbj_plot_data.", call. = FALSE)
  }
  G <- bbj_plot_data$G

  manhattan_top <- function(twasresults) {
    chr_len <- twasresults |>
      dplyr::group_by(CHR) |>
      dplyr::summarise(chr_len = max(BP))
    chr_pos <- chr_len |>
      dplyr::mutate(total = cumsum(chr_len) - chr_len)
    gene_pos <- chr_pos |>
      dplyr::left_join(twasresults, by = "CHR") |>
      dplyr::arrange(CHR, BP) |>
      dplyr::mutate(BPcum = BP + total)
    x_axis <- gene_pos |>
      dplyr::group_by(CHR) |>
      dplyr::summarise(center = (max(BPcum) + min(BPcum)) / 2)

    threshold <- -log10(0.05 / G)

    gene_pos <- gene_pos |>
      dplyr::mutate(
        col_group = ifelse(-log10(P) > threshold, "high", "low"),
        chr_idx = as.numeric(as.factor(CHR)),
        base_col = ifelse(chr_idx %% 2 == 1, "blue", "orange"),
        plot_col = dplyr::case_when(
          base_col == "blue" & col_group == "high" ~ "#1E90FF",
          base_col == "blue" & col_group == "low" ~ "#66BFFF",
          base_col == "orange" & col_group == "high" ~ "#FFA500",
          base_col == "orange" & col_group == "low" ~ "#FFBF66"
        )
      )

    gene_pos <- gene_pos |>
      dplyr::mutate(
        sig_level = dplyr::case_when(
          -log10(P) > threshold ~ "high",
          -log10(P) > threshold - 1 ~ "near_high",
          -log10(P) > threshold - 2 ~ "mid",
          -log10(P) > threshold - 3 ~ "near_low",
          TRUE ~ "low"
        )
      ) |>
      dplyr::filter(
        sig_level == "high" |
          (sig_level == "near_high" & stats::runif(dplyr::n()) < 0.8) |
          (sig_level == "mid" & stats::runif(dplyr::n()) < 0.4) |
          (sig_level == "near_low" & stats::runif(dplyr::n()) < 0.2) |
          (sig_level == "low" & stats::runif(dplyr::n()) < 0.05)
      )

    newdiscovery_points <- gene_pos |> dplyr::filter(NEW == "T")
    label_points <- gene_pos[gene_pos$GENE %in% c("LPL", "GATM") & gene_pos$NEW == "T", ][c(1, 4), ]
    label_points$label <- c("LPL-HDL", "GATM-Creatinine")

    p <- ggplot2::ggplot(gene_pos, ggplot2::aes(x = BPcum, y = -log10(P))) +
      ggplot2::geom_point(color = gene_pos$plot_col, alpha = 0.9, size = 4) +
      ggplot2::scale_x_continuous(label = x_axis$CHR, breaks = x_axis$center) +
      ggplot2::scale_y_continuous(expand = c(0, 0), limits = c(-0.4, max(-log10(gene_pos$P)) + 0.5)) +
      ggplot2::geom_hline(yintercept = threshold, color = "red", linetype = "dashed", size = 1.5) +
      # labs(y = "gmm -log10(P)") +
      ggplot2::labs(y = "TACO -log10(P)") +
      ggplot2::theme_bw() +
      ggplot2::theme(
        legend.position = "none",
        panel.border = ggplot2::element_blank(),
        axis.line.y = ggplot2::element_line(),
        panel.grid.major.x = ggplot2::element_blank(),
        panel.grid.minor.x = ggplot2::element_blank(),
        axis.line.x = ggplot2::element_line(),
        axis.ticks.x = ggplot2::element_line(),
        axis.text.x = ggplot2::element_text(vjust = -1),
        axis.title.x.bottom = ggplot2::element_blank(),
      ) +
      ggplot2::geom_point(
        data = newdiscovery_points,
        ggplot2::aes(x = BPcum, y = -log10(P)),
        shape = 17, color = "red", size = 4, inherit.aes = FALSE
      ) +
      ggplot2::geom_point(
        data = label_points,
        ggplot2::aes(x = BPcum, y = -log10(P)),
        shape = 24, fill = "yellow", color = "red", size = 4, stroke = 2, inherit.aes = FALSE
      ) +
      ggrepel::geom_label_repel(
        data = label_points,
        ggplot2::aes(x = BPcum, y = -log10(P), label = label),
        nudge_x = 0, nudge_y = 3,
        color = "black", size = 6, fontface = "bold", box.padding = 0.5, point.padding = 0.3, segment.color = "grey40", segment.size = 0.4, inherit.aes = FALSE
      )

    return(p)
  }

  manhattan_down <- function(twasresults) {
    chr_len <- twasresults |>
      dplyr::group_by(CHR) |>
      dplyr::summarise(chr_len = max(BP))
    chr_pos <- chr_len |>
      dplyr::mutate(total = cumsum(chr_len) - chr_len)
    gene_pos <- chr_pos |>
      dplyr::left_join(twasresults, by = "CHR") |>
      dplyr::arrange(CHR, BP) |>
      dplyr::mutate(BPcum = BP + total)
    x_axis <- gene_pos |>
      dplyr::group_by(CHR) |>
      dplyr::summarise(center = (max(BPcum) + min(BPcum)) / 2)

    threshold <- -log10(0.05 / G)

    gene_pos <- gene_pos |>
      dplyr::mutate(
        col_group = ifelse(-log10(P) > threshold, "high", "low"),
        chr_idx = as.numeric(as.factor(CHR)),
        base_col = ifelse(chr_idx %% 2 == 1, "blue", "orange"),
        plot_col = dplyr::case_when(
          base_col == "blue" & col_group == "high" ~ "#1E90FF",
          base_col == "blue" & col_group == "low" ~ "#66BFFF",
          base_col == "orange" & col_group == "high" ~ "#FFA500",
          base_col == "orange" & col_group == "low" ~ "#FFBF66"
        )
      )

    gene_pos <- gene_pos |>
      dplyr::mutate(
        sig_level = dplyr::case_when(
          -log10(P) > threshold ~ "high",
          -log10(P) > threshold - 1 ~ "near_high",
          -log10(P) > threshold - 2 ~ "mid",
          -log10(P) > threshold - 3 ~ "near_low",
          TRUE ~ "low"
        )
      ) |>
      dplyr::filter(
        sig_level == "high" |
          (sig_level == "near_high" & stats::runif(dplyr::n()) < 0.8) |
          (sig_level == "mid" & stats::runif(dplyr::n()) < 0.4) |
          (sig_level == "near_low" & stats::runif(dplyr::n()) < 0.2) |
          (sig_level == "low" & stats::runif(dplyr::n()) < 0.05)
      )

    p <- ggplot2::ggplot(gene_pos, ggplot2::aes(x = BPcum, y = -log10(P))) +
      ggplot2::geom_point(color = gene_pos$plot_col, alpha = 0.9, size = 4) +
      ggplot2::scale_x_continuous(label = x_axis$CHR, breaks = x_axis$center, sec.axis = ggplot2::dup_axis()) +
      ggplot2::geom_hline(yintercept = threshold, color = "red", linetype = "dashed", size = 1.5) +
      ggplot2::labs(x = "Chromosome", y = expression("TACO (" * rho[alpha] * " = 0) -log10(P)")) +
      ggplot2::theme_bw() +
      ggplot2::theme(
        legend.position = "none",
        panel.border = ggplot2::element_blank(),
        axis.line.y = ggplot2::element_line(),
        panel.grid.major.x = ggplot2::element_blank(),
        panel.grid.minor.x = ggplot2::element_blank(),
        axis.line.x = ggplot2::element_line(),
        axis.ticks.x = ggplot2::element_line(),
        axis.title.x = ggplot2::element_blank(),
        axis.text.x.bottom = ggplot2::element_blank(),
        axis.ticks.x.bottom = ggplot2::element_blank(),
        axis.line.x.bottom = ggplot2::element_blank(),
        axis.text.x = ggplot2::element_blank()
      ) +
      ggplot2::scale_y_reverse(breaks = c(0, 10, 20))
    return(p)
  }

  gmm_twas <- bbj_plot_data$gmm_twas
  grex0_twas <- bbj_plot_data$grex0_twas

  ymax_grex0 <- max(-log10(grex0_twas$P), na.rm = TRUE)
  ymax_gmm <- max(-log10(gmm_twas$P), na.rm = TRUE)
  fig_top <- manhattan_top(gmm_twas) + ggplot2::theme(text = ggplot2::element_text(size = 20), axis.title = ggplot2::element_text(size = 20))
  fig_down <- manhattan_down(grex0_twas) + ggplot2::theme(text = ggplot2::element_text(size = 20), axis.title = ggplot2::element_text(size = 20))

  fig_top / fig_down + patchwork::plot_layout(heights = c(ymax_gmm, ymax_grex0))
}

tacoAna2_bbj_plot_grex_correlation_by_trait <- function(bbj_plot_data) {
  tacoAna2_bbj_require_pkgs(c("ggplot2"))
  tacoAna2_assert_plot_data(bbj_plot_data)
  if (!is.null(bbj_plot_data$panelC)) {
    return(bbj_plot_data$panelC)
  }

  # Exact Fig C port: bar_plot_rgrexx_by_type
  if (is.null(bbj_plot_data$rgrexx) || all(is.na(bbj_plot_data$rgrexx))) {
    stop("bbj_plot_data$rgrexx missing/NA. Re-generate extdata via analysis/tmp/extdata_bbj.R", call. = FALSE)
  }

  bar_plot_rgrexx_by_type <- function(dataset,
                                      phe_vec,
                                      pheno_type_vec,
                                      rgrexx_vec,
                                      type_order = c("Metabolic", "Blood", "Liver-Kidney", "Others"),
                                      type_colors = c(
                                        "Metabolic" = "#377EB8",
                                        "Blood" = "#E41A1C",
                                        "Liver-Kidney" = "#984EA3",
                                        "Others" = "#4DAF4A"
                                      )) {
    sum_dat <- bbj_plot_data$sum_dat
    id <- which(sum_dat[, dataset] == "T")
    base_df <- data.frame(
      trait = phe_vec[id],
      pheno_type = pheno_type_vec[id],
      rgrexx = rgrexx_vec[id],
      stringsAsFactors = FALSE
    )
    base_df$pheno_type[is.na(base_df$pheno_type)] <- "Others"
    type_present <- intersect(type_order, unique(base_df$pheno_type))
    type_order_final <- c(type_present, setdiff(unique(base_df$pheno_type), type_present))
    parts <- lapply(type_order_final, function(tp) {
      sub <- base_df[base_df$pheno_type == tp, ]
      if (nrow(sub) == 0) {
        return(NULL)
      }
      sub <- sub[order(-sub$rgrexx), ]
      data.frame(
        x_id = paste(sub$trait, tp, sep = "|||"),
        trait = sub$trait,
        pheno_type = tp,
        value = sub$rgrexx,
        stringsAsFactors = FALSE
      )
    })
    parts <- Filter(Negate(is.null), parts)
    gaps <- paste0(".gap", seq_len(length(parts) - 1))
    x_levels <- unlist(lapply(seq_along(parts), function(i) {
      ids <- parts[[i]]$x_id
      if (i < length(parts)) c(ids, gaps[i]) else ids
    }))
    dat <- do.call(rbind, parts)
    dat$x_id <- factor(dat$x_id, levels = x_levels)

    x_lab_fun <- function(lv) {
      ifelse(grepl("^\\.gap", lv), "", sub("\\|\\|\\|.*$", "", lv))
    }

    lvl <- levels(dat$x_id)
    type_bounds <- lapply(seq_along(parts), function(i) {
      ids <- parts[[i]]$x_id
      rng <- which(lvl %in% ids)
      data.frame(
        pheno_type = unique(parts[[i]]$pheno_type),
        xmin = min(rng) - 0.4,
        xmax = max(rng) + 0.4
      )
    })
    type_bounds <- do.call(rbind, type_bounds)

    all_types <- unique(c(names(type_colors), type_order_final))
    if (!all(all_types %in% names(type_colors))) {
      missing <- setdiff(all_types, names(type_colors))
      type_colors <- c(type_colors, stats::setNames(rep("#7f7f7f", length(missing)), missing))
    }
    light_cols <- type_colors

    p <- ggplot2::ggplot(dat, ggplot2::aes(x = x_id, y = value, fill = pheno_type)) +
      ggplot2::geom_bar(stat = "identity", alpha = 0.7, ggplot2::aes(color = pheno_type)) +
      ggplot2::scale_fill_manual(values = light_cols) +
      ggplot2::scale_color_manual(values = light_cols) +
      ggplot2::scale_x_discrete(labels = x_lab_fun, drop = FALSE) +
      ggplot2::labs(x = "Traits", y = "Correlation of GReX") +
      ggplot2::theme_classic() +
      ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1), axis.ticks.x = ggplot2::element_blank()) +
      ggplot2::guides(color = "none")

    y_top <- max(dat$value, na.rm = TRUE) * 1.06
    for (i in seq_len(nrow(type_bounds))) {
      tp <- type_bounds$pheno_type[i]
      col <- type_colors[[tp]]
      p <- p +
        ggplot2::annotate(
          "segment",
          x = type_bounds$xmin[i], xend = type_bounds$xmax[i],
          y = y_top, yend = y_top, colour = col, size = 1.5
        ) +
        ggplot2::annotate(
          "text",
          x = mean(c(type_bounds$xmin[i], type_bounds$xmax[i])),
          y = y_top * 1.05,
          label = tp, colour = col, size = 6
        )
    }
    p
  }

  bar_plot_rgrexx_by_type("eas_bbj", bbj_plot_data$pheno_name, bbj_plot_data$pheno_type, bbj_plot_data$rgrexx) +
    ggplot2::theme(legend.position = "none", text = ggplot2::element_text(size = 20), axis.title = ggplot2::element_text(size = 20))
}

tacoAna2_bbj_plot_effective_sample_size_compare <- function(bbj_plot_data) {
  tacoAna2_bbj_require_pkgs(c("ggplot2"))
  tacoAna2_assert_plot_data(bbj_plot_data)
  if (!is.null(bbj_plot_data$panelD)) {
    return(bbj_plot_data$panelD)
  }

  # Fallback: reproduce Fig D from eas_bbj_dat (ported from fig_bbj_update.Rmd)
  if (is.null(bbj_plot_data$sum_dat) || is.null(bbj_plot_data$eas_bbj_dat)) {
    stop("Need `sum_dat` and `eas_bbj_dat` to compute panel D.", call. = FALSE)
  }
  (sum_dat <- bbj_plot_data$sum_dat)
  (eas_bbj_dat <- bbj_plot_data$eas_bbj_dat)

  effplot <- function(x, y, pheno) {
    df <- data.frame(x = x, y = y, pheno = pheno)
    ggplot2::ggplot(df, ggplot2::aes(x = x, y = y)) +
      ggplot2::geom_point(color = "#4B9CD3", size = 4, alpha = 0.8) +
      ggrepel::geom_label_repel(
        ggplot2::aes(label = pheno),
        fill = scales::alpha("white", 0.6),
        color = "#333333", fontface = "bold", size = 6
      ) +
      ggplot2::geom_abline(intercept = 0, slope = 1) +
      ggplot2::theme_classic() +
      ggplot2::theme(
        legend.position = "none",
        panel.grid = ggplot2::element_blank(),
        strip.background = ggplot2::element_blank(),
        panel.border = ggplot2::element_blank(),
        axis.line = ggplot2::element_line(),
        plot.title = ggplot2::element_text(face = "bold"),
        axis.title = ggplot2::element_text()
      )
  }

  id <- which(sum_dat[, "eas_bbj"] == "T")
  eff_gmm <- ifelse(as.numeric(eas_bbj_dat$ngmm[id]) < 0, 0, as.numeric(eas_bbj_dat$ngmm[id]))
  eff_grex0 <- ifelse(as.numeric(eas_bbj_dat$ngrex0[id]) < 0, 0, as.numeric(eas_bbj_dat$ngrex0[id]))
  pheno <- eas_bbj_dat$pheno_name[id]

  effplot(eff_grex0, eff_gmm, pheno) +
    ggplot2::labs(
      x = expression("TACO (" * rho[alpha] * " = 0) effective sample size"),
      y = "TACO effective sample size"
    ) +
    ggplot2::theme(
      text = ggplot2::element_text(size = 20),
      axis.title = ggplot2::element_text(size = 20)
    )
}

tacoAna2_bbj_plot_bonf_sig_gene_counts_by_category <- function(bbj_plot_data) {
  p <- tacoAna2_bar_plot_genenum_by_type(bbj_plot_data, dataset = "eas_bbj")
  p + ggplot2::theme(
    legend.position = c(1, 0),
    legend.justification = c(1, 0),
    legend.direction = "horizontal",
    legend.box.margin = ggplot2::margin(205, 0, 0, 0),
    legend.title = ggplot2::element_blank(),
    text = ggplot2::element_text(size = 20),
    axis.title = ggplot2::element_text(size = 20)
  )
}

tacoAna2_bbj_plot_grex_corr_vs_eff_n_gain <- function(bbj_plot_data) {
  tacoAna2_bbj_require_pkgs(c("ggplot2"))
  tacoAna2_assert_plot_data(bbj_plot_data)
  if (!is.null(bbj_plot_data$panelF)) {
    return(bbj_plot_data$panelF)
  }

  # Exact Fig E port (called Panel F in the vignette)
  tacoAna2_bbj_require_pkgs(c("ggrepel", "ggpmisc", "scales"))
  if (is.null(bbj_plot_data$eff_df)) {
    stop("Need `eff_df` in bbj_plot_data. Re-generate extdata via analysis/tmp/extdata_bbj.R", call. = FALSE)
  }
  df <- bbj_plot_data$eff_df

  corrplot <- function(x, y, pheno) {
    df0 <- data.frame(x = x, y = y, pheno = pheno)
    ggplot2::ggplot(df0, ggplot2::aes(x = x, y = y)) +
      ggplot2::geom_point(color = "#4B9CD3", size = 4, alpha = 0.8) +
      ggrepel::geom_label_repel(
        ggplot2::aes(label = pheno),
        fill = scales::alpha("white", 0.6),
        color = "#333333",
        fontface = "bold",
        size = 6
      ) +
      ggplot2::geom_smooth(method = "lm", col = "#E69F00", linetype = "dashed", size = 1.5) +
      ggpmisc::stat_poly_eq(
        ggplot2::aes(label = paste(..eq.label.., ..rr.label.., sep = "~~~")),
        formula = y ~ x,
        parse = TRUE,
        size = 6,
        label.x = "right",
        label.y = "bottom"
      ) +
      ggplot2::geom_hline(yintercept = 0, color = "red", linetype = "dashed", size = 1.5) +
      ggplot2::scale_y_continuous(limits = c(NA, 1.0), breaks = pretty(c(min(y), 0.2, 0.4, 0.6, 0.8, 1.0))) +
      ggplot2::labs(x = "Correlation of GReX", y = "Tanh improvement of effective sample size") +
      ggplot2::theme_classic() +
      ggplot2::theme(
        legend.position = "none",
        panel.grid = ggplot2::element_blank(),
        strip.background = ggplot2::element_blank(),
        panel.border = ggplot2::element_blank(),
        axis.line = ggplot2::element_line(),
        plot.title = ggplot2::element_text(face = "bold"),
        axis.title = ggplot2::element_text()
      )
  }

  corrplot(df$rgrexx, df$eff, df$pheno) +
    ggplot2::theme(text = ggplot2::element_text(size = 20), axis.title = ggplot2::element_text(size = 20))
}
