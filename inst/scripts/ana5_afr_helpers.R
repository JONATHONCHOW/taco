## Helper functions for the ana5_afr vignette.

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(ggrepel)
  library(scales)
})

`%>%` <- dplyr::`%>%`

if (exists("pvalue", mode = "function")) {
  rm(pvalue)
}

tacoAna5_mix_col <- function(col, bg = "#FFFFFF", p = 0.3) {
  col_rgb <- grDevices::col2rgb(col) / 255
  bg_rgb <- grDevices::col2rgb(bg) / 255
  out <- (1 - p) * col_rgb + p * bg_rgb
  grDevices::rgb(out[1, ], out[2, ], out[3, ], maxColorValue = 1)
}

tacoAna5_lighten <- function(col, p = 0.3) tacoAna5_mix_col(col, "#FFFFFF", p)

tacoAna5_darken <- function(col, p = 0.2) tacoAna5_mix_col(col, "#000000", p)

# Fig A and B
tacoAna5_plot_gene_counts_by_trait_category <- function(dataset,
                                                        pheno_name_vec,
                                                        pheno_type_vec,
                                                        sum_dat,
                                                        dat_in,
                                                        type_order = c("Metabolic", "Blood", "Liver-Kidney", "Others"),
                                                        type_colors = c(
                                                          "Metabolic" = "#377EB8",
                                                          "Blood" = "#E41A1C",
                                                          "Liver-Kidney" = "#984EA3",
                                                          "Others" = "#4DAF4A"
                                                        )) {
  id <- which(sum_dat[, dataset] == "T")

  map_df <- data.frame(
    trait = pheno_name_vec,
    pheno_type = pheno_type_vec,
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
    type_colors <- c(type_colors, setNames(rep("#7f7f7f", length(missing)), missing))
  }
  shade_df <- expand.grid(
    pheno_type = unique(type_order_final),
    methods = c("gmm", "grex0"),
    stringsAsFactors = FALSE
  )
  shade_df$key <- paste(shade_df$pheno_type, shade_df$methods, sep = "_")
  shade_df$color <- mapply(function(tp, m) {
    base_col <- type_colors[[tp]]
    if (m == "gmm") tacoAna5_lighten(base_col, 0.35) else tacoAna5_darken(base_col, 0.22)
  }, shade_df$pheno_type, shade_df$methods)
  shade_map <- setNames(shade_df$color, shade_df$key)

  p <- ggplot(dat, aes(
    x = x_id, y = value,
    fill = interaction(pheno_type, methods, sep = "_"),
    color = interaction(pheno_type, methods, sep = "_")
  )) +
    geom_bar(stat = "identity", alpha = 0.7) +
    geom_line(
      data = line_data,
      aes(y = linevalue, group = interaction(pheno_type, methods, sep = "_"), linetype = methods),
      size = 1.5
    ) +
    geom_point(
      data = line_data,
      aes(y = linevalue, shape = methods),
      size = 4
    ) +
    scale_fill_manual(name = "Pheno VS Methods", values = shade_map, guide = "none") +
    scale_color_manual(name = "Pheno VS Methods", values = shade_map, guide = "none") +
    scale_linetype_manual(
      name = "Method",
      values = c(gmm = "solid", grex0 = "dashed"),
      labels = c("TACO", expression("TACO (" * rho[alpha] * " = 0)"))
    ) +
    scale_shape_manual(
      name = "Method",
      values = c(gmm = 16, grex0 = 17),
      labels = c("TACO", expression("TACO (" * rho[alpha] * " = 0)"))
    ) +
    scale_x_discrete(labels = x_lab_fun, drop = FALSE) +
    labs(x = "Traits", y = "Number of significant genes") +
    theme_classic() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    guides(color = "none")

  y_top <- max(line_data$linevalue, na.rm = TRUE) * 1.06
  for (i in seq_len(nrow(type_bounds))) {
    tp <- type_bounds$pheno_type[i]
    col <- if (tp %in% names(type_colors)) type_colors[[tp]] else "black"
    p <- p +
      annotate("segment",
        x = type_bounds$xmin[i], xend = type_bounds$xmax[i],
        y = y_top, yend = y_top, colour = col, size = 1.5
      ) +
      annotate("text",
        x = mean(c(type_bounds$xmin[i], type_bounds$xmax[i])),
        y = y_top * 1.05,
        label = tp, colour = col, size = 6
      )
  }

  p
}

tacoAna5_revlog_trans <- function(base = exp(1)) {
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

tacoAna5_plot_height_qq_4methods <- function(ps1, ps2, ps3, ps4, methods, ci = 0.95, p_thresh = 1e-20, breakpoint = 1e-2, p_hline = NULL, plot_title = NULL,
                                             plot_colors = c(aa = "#FFD633", bb = "#66CCFF", cc = "#FF66B2", dd = "#33CC99")) {
  # In the reference script, methods are simple strings ("1".."4") then
  # labels/colors are applied via scale_colour_manual() externally.
  methods_key <- as.character(methods)
  dat1 <- data.frame(pvalue = as.numeric(ps1))
  dat2 <- data.frame(pvalue = as.numeric(ps2))
  dat3 <- data.frame(pvalue = as.numeric(ps3))
  dat4 <- data.frame(pvalue = as.numeric(ps4))

  df_NTC <- rbind(
    dplyr::mutate(dat1, method = methods_key[1]),
    dplyr::mutate(dat2, method = methods_key[2]),
    dplyr::mutate(dat3, method = methods_key[3]),
    dplyr::mutate(dat4, method = methods_key[4])
  )
  df_NTC <- dplyr::arrange(
    dplyr::mutate(df_NTC, method = factor(as.character(method), levels = methods_key, labels = methods_key)),
    method
  )

  df <- df_NTC %>%
    dplyr::group_by(method) %>%
    dplyr::mutate(
      r = dplyr::row_number(pvalue),
      expected = stats::ppoints(dplyr::n())[r],
      clower = stats::qbeta(p = (1 - ci) / 2, shape1 = r, shape2 = dplyr::n() + 1 - r),
      cupper = stats::qbeta(p = (1 + ci) / 2, shape1 = r, shape2 = dplyr::n() + 1 - r)
    ) %>%
    dplyr::ungroup() %>%
    dplyr::mutate()

  df <- df %>%
    dplyr::mutate(
      clower = ifelse(method == df[which.max(df$r), ]$method, clower, NA),
      cupper = ifelse(method == df[which.max(df$r), ]$method, cupper, NA),
      pvalue = ifelse(pvalue < p_thresh, p_thresh, pvalue)
    )

  p_val <- ggplot(df, aes(x = expected, y = pvalue, group = method, ymin = clower, ymax = cupper)) +
    geom_point(data = dplyr::filter(df, expected < breakpoint), aes(color = method), alpha = 0.75, size = 4) +
    geom_line(data = dplyr::filter(df, expected >= breakpoint), aes(color = method), alpha = 0.75, size = 1.5) +
    geom_ribbon(alpha = 0.2) +
    geom_abline(intercept = 0, slope = 1) +
    scale_colour_manual(values = setNames(plot_colors[c("aa", "bb", "cc", "dd")], NULL), name = "Method") +
    scale_x_continuous(
      trans = tacoAna5_revlog_trans(base = 10),
      breaks = c(1, 0.1, 0.01, 0.001, 0.001),
      labels = c("1e+00", "1e-01", "1e-02", "1e-03", "")
    ) +
    scale_y_continuous(trans = tacoAna5_revlog_trans(base = 10)) +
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
    guides(colour = guide_legend(override.aes = list(alpha = 1))) +
    (if (!is.null(p_hline)) geom_hline(yintercept = p_hline, linetype = "dashed") else NULL)

  p_val
}

tacoAna5_plot_manhattan_top_gmm <- function(twasresults) {
  chr_len <- twasresults %>%
    dplyr::group_by(CHR) %>%
    dplyr::summarise(chr_len = max(BP), .groups = "drop")
  chr_pos <- chr_len %>%
    dplyr::mutate(total = cumsum(chr_len) - chr_len)
  gene_pos <- chr_pos %>%
    dplyr::left_join(twasresults, ., by = "CHR") %>%
    dplyr::arrange(CHR, BP) %>%
    dplyr::mutate(BPcum = BP + total)
  x_axis <- gene_pos %>%
    dplyr::group_by(CHR) %>%
    dplyr::summarize(center = (max(BPcum) + min(BPcum)) / 2, .groups = "drop")

  threshold <- -log10(0.05 / nrow(gene_pos))

  gene_pos <- gene_pos %>%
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

  highlighted_points <- dplyr::filter(gene_pos, -log10(P) > threshold)

  ggplot(gene_pos, aes(x = BPcum, y = -log10(P))) +
    geom_point(color = gene_pos$plot_col, alpha = 0.9, size = 4) +
    scale_x_continuous(
      label = c("1", "", "", "4", "", "", "", "8", "", "", "", "", "13", "", "", "", "", "", "", "", "", "22"),
      breaks = x_axis$center
    ) +
    scale_y_continuous(expand = c(0, 0), limits = c(-0.4, NA)) +
    geom_hline(yintercept = threshold, color = "red", linetype = "dashed", size = 1.5) +
    labs(y = "TACO -log10(P)") +
    theme_bw() +
    theme(
      legend.position = "none",
      panel.border = element_blank(),
      axis.line.y = element_line(),
      panel.grid.major.x = element_blank(),
      panel.grid.minor.x = element_blank(),
      axis.line.x = element_line(),
      axis.ticks.x = element_line(),
      axis.text.x = element_text(vjust = -1),
      axis.title.x.bottom = element_blank()
    ) +
    geom_point(
      data = highlighted_points,
      aes(x = BPcum, y = -log10(P)),
      shape = 2, color = "red", size = 4
    ) +
    ggrepel::geom_text_repel(
      data = highlighted_points,
      aes(x = BPcum, y = -log10(P) + 0.5, label = GENE),
      color = "black", fontface = "bold", size = 6, nudge_x = 0, nudge_y = 0.5
    )
}

tacoAna5_plot_manhattan_bottom_grex0 <- function(twasresults) {
  chr_len <- twasresults %>%
    dplyr::group_by(CHR) %>%
    dplyr::summarise(chr_len = max(BP), .groups = "drop")
  chr_pos <- chr_len %>%
    dplyr::mutate(total = cumsum(chr_len) - chr_len)
  gene_pos <- chr_pos %>%
    dplyr::left_join(twasresults, ., by = "CHR") %>%
    dplyr::arrange(CHR, BP) %>%
    dplyr::mutate(BPcum = BP + total)
  x_axis <- gene_pos %>%
    dplyr::group_by(CHR) %>%
    dplyr::summarize(center = (max(BPcum) + min(BPcum)) / 2, .groups = "drop")

  threshold <- -log10(0.05 / nrow(gene_pos))

  gene_pos <- gene_pos %>%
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

  highlighted_points <- dplyr::filter(gene_pos, -log10(P) > threshold)

  ggplot(gene_pos, aes(x = BPcum, y = -log10(P))) +
    geom_point(color = gene_pos$plot_col, alpha = 0.9, size = 4) +
    scale_x_continuous(label = x_axis$CHR, breaks = x_axis$center, sec.axis = dup_axis()) +
    geom_hline(yintercept = threshold, color = "red", linetype = "dashed", size = 1.5) +
    labs(x = "Chromosome", y = expression("TACO (" * rho[alpha] * " = 0) -log10(P)")) +
    theme_bw() +
    theme(
      legend.position = "none",
      panel.border = element_blank(),
      axis.line.y = element_line(),
      panel.grid.major.x = element_blank(),
      panel.grid.minor.x = element_blank(),
      axis.line.x = element_line(),
      axis.ticks.x = element_line(),
      axis.title.x = element_blank(),
      axis.text.x.bottom = element_blank(),
      axis.ticks.x.bottom = element_blank(),
      axis.line.x.bottom = element_blank(),
      axis.text.x = element_blank()
    ) +
    geom_point(
      data = highlighted_points,
      aes(x = BPcum, y = -log10(P)),
      shape = 2, color = "red", size = 4
    ) +
    ggrepel::geom_text_repel(
      data = highlighted_points,
      aes(x = BPcum, y = -log10(P) + 0.5, label = GENE),
      color = "black", fontface = "bold", size = 6, nudge_x = 0, nudge_y = -0.5
    ) +
    scale_y_reverse(expand = c(0, 0), breaks = c(0, 3, 7))
}

tacoAna5_plot_scatter_neglog10p_gmm_vs_grex0 <- function(ps1, ps2, gene, p_thresh = 1e-10, plot_title = NULL) {
  p_thresh <- 0.05 / length(gene)
  df <- data.frame(gmm = ps1, grex0 = ps2, gene = gene) %>%
    dplyr::mutate(
      color_label = ifelse(gmm < p_thresh | grex0 < p_thresh, "Below Threshold", "Above Threshold"),
      shape_label = ifelse(gmm < p_thresh | grex0 < p_thresh, 16, 16)
    )

  ggplot(df, aes(x = grex0, y = gmm, color = color_label, shape = shape_label)) +
    geom_point(aes(color = color_label), alpha = 0.3, size = 4) +
    geom_point(
      data = df[df$color_label == "Below Threshold", ],
      aes(x = grex0, y = gmm),
      shape = 2, color = "red", size = 4
    ) +
    ggrepel::geom_text_repel(
      aes(label = ifelse(color_label == "Below Threshold", gene, NA)),
      color = "black", fontface = "bold", size = 6
    ) +
    geom_abline(intercept = 0, slope = 1) +
    geom_rect(
      aes(xmin = p_thresh, xmax = max(df$grex0), ymin = p_thresh, ymax = max(df$gmm)),
      fill = "transparent", color = "red", linetype = "dashed", size = 1.5
    ) +
    scale_x_continuous(trans = tacoAna5_revlog_trans(base = 10)) +
    scale_y_continuous(trans = tacoAna5_revlog_trans(base = 10)) +
    scale_color_manual(values = c("Below Threshold" = "#0088FF", "Above Threshold" = "#66CCFF")) +
    scale_shape_identity() +
    xlab(expression("TACO (" * rho[alpha] * " = 0)")) +
    ylab("TACO") +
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
}

tacoAna5_plot_all_traits_qq_3methods <- function(ps1, ps2, ps3, methods, ci = 0.95, p_thresh = 1e-20, breakpoint = 5e-2, p_hline = NULL, plot_title = NULL,
                                                 plot_colors = c(aa = "#FF1493", bb = "#00C853", cc = "#0072FF")) {
  methods_key <- vapply(methods, function(m) paste(deparse(m), collapse = ""), character(1))
  dat1 <- data.frame(pvalue = as.numeric(ps1))
  dat2 <- data.frame(pvalue = as.numeric(ps2))
  dat3 <- data.frame(pvalue = as.numeric(ps3))

  df_NTC <- rbind(
    dplyr::mutate(dat1, method = methods_key[1]),
    dplyr::mutate(dat2, method = methods_key[2]),
    dplyr::mutate(dat3, method = methods_key[3])
  )
  df_NTC <- dplyr::arrange(
    dplyr::mutate(df_NTC, method = factor(as.character(method), levels = methods_key, labels = methods_key)),
    method
  )

  df <- df_NTC %>%
    dplyr::group_by(method) %>%
    dplyr::arrange(pvalue, .by_group = TRUE) %>%
    dplyr::mutate(
      r = dplyr::row_number(),
      expected = stats::ppoints(dplyr::n())[r],
      clower = stats::qbeta(p = (1 - ci) / 2, shape1 = r, shape2 = dplyr::n() + 1 - r),
      cupper = stats::qbeta(p = (1 + ci) / 2, shape1 = r, shape2 = dplyr::n() + 1 - r)
    ) %>%
    dplyr::ungroup()

  df <- df %>%
    dplyr::mutate(
      clower = ifelse(method == df[which.max(df$r), ]$method, clower, NA),
      cupper = ifelse(method == df[which.max(df$r), ]$method, cupper, NA),
      pvalue = ifelse(pvalue < p_thresh, p_thresh, pvalue)
    )

  p_val <- ggplot(df, aes(x = expected, y = pvalue, group = method, ymin = clower, ymax = cupper)) +
    geom_point(data = dplyr::filter(df, expected < breakpoint), aes(color = method), alpha = 0.75, size = 4) +
    geom_line(data = dplyr::filter(df, expected >= breakpoint), aes(color = method), alpha = 0.75, size = 1.5) +
    geom_ribbon(alpha = 0.2) +
    geom_abline(intercept = 0, slope = 1) +
    scale_colour_manual(
      values = setNames(plot_colors[c("aa", "bb", "cc")], methods_key),
      breaks = methods_key,
      labels = methods,
      name = "Method"
    ) +
    scale_x_continuous(trans = tacoAna5_revlog_trans(base = 10)) +
    scale_y_continuous(trans = tacoAna5_revlog_trans(base = 10)) +
    xlab(expression(paste("Theoretical p-value"))) +
    ylab(expression(paste("Experimental p-value"))) +
    ggtitle(plot_title) +
    theme_bw() +
    theme(
      legend.position = c(0.37, 0.9),
      legend.background = element_rect(fill = "transparent", colour = NA),
      legend.title = element_blank(),
      panel.grid = element_blank(),
      strip.background = element_blank(),
      panel.border = element_blank(),
      axis.line = element_line(),
      plot.title = element_text(hjust = 0.5)
    ) +
    guides(colour = guide_legend(override.aes = list(alpha = 1))) +
    (if (!is.null(p_hline)) geom_hline(yintercept = p_hline, linetype = "dashed") else NULL)

  p_val
}
