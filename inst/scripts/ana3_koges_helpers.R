## Helper functions for the ana3_koges vignette.

tacoAna3_mix_col <- function(col, bg = "#FFFFFF", p = 0.3) {
  col_rgb <- grDevices::col2rgb(col) / 255
  bg_rgb <- grDevices::col2rgb(bg) / 255
  out <- (1 - p) * col_rgb + p * bg_rgb
  grDevices::rgb(out[1, ], out[2, ], out[3, ], maxColorValue = 1)
}

tacoAna3_lighten <- function(col, p = 0.3) tacoAna3_mix_col(col, "#FFFFFF", p)

tacoAna3_darken <- function(col, p = 0.2) tacoAna3_mix_col(col, "#000000", p)

tacoAna3_plot_bonf_sig_gene_counts_by_trait_category <- function(dataset,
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

  line_data <- stats::aggregate(
    linevalue ~ x_id + trait + pheno_type + methods,
    dat, sum
  )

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
      xmax = max(rng) + 0.4,
      stringsAsFactors = FALSE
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
    if (m == "gmm") tacoAna3_lighten(base_col, 0.35) else tacoAna3_darken(base_col, 0.22)
  }, shade_df$pheno_type, shade_df$methods)
  shade_map <- stats::setNames(shade_df$color, shade_df$key)

  p <- ggplot2::ggplot(
    dat,
    ggplot2::aes(
      x = x_id, y = value,
      fill = interaction(pheno_type, methods, sep = "_"),
      color = interaction(pheno_type, methods, sep = "_")
    )
  ) +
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
    ggplot2::scale_fill_manual(name = "Pheno VS Methods", values = shade_map, guide = "none") +
    ggplot2::scale_color_manual(name = "Pheno VS Methods", values = shade_map, guide = "none") +
    ggplot2::scale_linetype_manual(
      name = "Method",
      values = c(gmm = "solid", grex0 = "dashed"),
      labels = c(
        "TACO",
        expression("TACO (" * rho[alpha] * " = 0)")
      )
    ) +
    ggplot2::scale_shape_manual(
      name = "Method",
      values = c(gmm = 16, grex0 = 17),
      labels = c(
        "TACO",
        expression("TACO (" * rho[alpha] * " = 0)")
      )
    ) +
    ggplot2::scale_x_discrete(labels = x_lab_fun, drop = FALSE) +
    ggplot2::labs(x = "Traits", y = "Number of significant genes") +
    ggplot2::theme_classic() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)) +
    ggplot2::guides(color = "none")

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
        label = tp,
        colour = col,
        size = 6
      )
  }

  p
}

# Fig B plotter
tacoAna3_plot_effective_sample_size_scatter <- function(x, y, pheno) {
  df <- data.frame(x = x, y = y, pheno = pheno, stringsAsFactors = FALSE)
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

# Fig C helpers
tacoAna3_revlog_trans <- function(base = exp(1)) {
  trans <- function(x) {
    -log(x, base)
  }
  inv <- function(x) {
    base^(-x)
  }
  scales::trans_new(
    name = paste("revlog-", base, sep = ""),
    transform = trans,
    inverse = inv,
    breaks = scales::log_breaks(base = base),
    domain = c(1e-100, Inf)
  )
}

tacoAna3_plot_replication_qq_curves <- function(ps1,
                                                ps2,
                                                ps3,
                                                ps4,
                                                methods,
                                                ci = 0.95,
                                                p_thresh = 1e-20,
                                                breakpoint = 1e-2,
                                                p_hline = NULL,
                                                plot_title = NULL,
                                                plot_colors = c(
                                                  aa = "#FFD633",
                                                  bb = "#66CCFF",
                                                  cc = "#FF66B2",
                                                  dd = "#33CC99"
                                                )) {
  dat1 <- data.frame(pvalue = ps1)
  dat2 <- data.frame(pvalue = ps2)
  dat3 <- data.frame(pvalue = ps3)
  dat4 <- data.frame(pvalue = ps4)

  df_NTC <- rbind(
    dplyr::mutate(dat1, method = methods[1]),
    dplyr::mutate(dat2, method = methods[2]),
    dplyr::mutate(dat3, method = methods[3]),
    dplyr::mutate(dat4, method = methods[4])
  ) |>
    dplyr::mutate(method = factor(x = as.character(method), levels = methods, labels = methods)) |>
    dplyr::arrange(method)

  df <- df_NTC |>
    dplyr::group_by(method) |>
    dplyr::mutate(
      r = dplyr::row_number(pvalue),
      expected = stats::ppoints(dplyr::n())[r],
      clower = stats::qbeta(p = (1 - ci) / 2, shape1 = r, shape2 = dplyr::n() + 1 - r),
      cupper = stats::qbeta(p = (1 + ci) / 2, shape1 = r, shape2 = dplyr::n() + 1 - r)
    ) |>
    dplyr::ungroup() |>
    dplyr::mutate()

  df <- df |>
    dplyr::mutate(
      clower = ifelse(method == df[which.max(df$r), ]$method, clower, NA),
      cupper = ifelse(method == df[which.max(df$r), ]$method, cupper, NA)
    ) |>
    dplyr::mutate(pvalue = ifelse(pvalue < p_thresh, p_thresh, pvalue))

  p_val <- ggplot2::ggplot(df, ggplot2::aes(x = expected, y = pvalue, group = method, ymin = clower, ymax = cupper)) +
    ggplot2::geom_point(data = dplyr::filter(df, expected < breakpoint), ggplot2::aes(color = method), alpha = 0.75, size = 4) +
    ggplot2::geom_line(data = dplyr::filter(df, expected >= breakpoint), ggplot2::aes(color = method), alpha = 0.75, size = 1.5) +
    ggplot2::geom_ribbon(alpha = 0.2) +
    ggplot2::geom_abline(intercept = 0, slope = 1) +
    ggplot2::scale_colour_manual(values = stats::setNames(plot_colors[c("aa", "bb", "cc", "dd")], NULL), name = "Method") +
    ggplot2::scale_x_continuous(
      trans = tacoAna3_revlog_trans(base = 10),
      breaks = c(1, 0.1, 0.01, 0.001, 0.001),
      labels = c("1e+00", "1e-01", "1e-02", "1e-03", "")
    ) +
    ggplot2::scale_y_continuous(trans = tacoAna3_revlog_trans(base = 10)) +
    ggplot2::xlab(expression(paste("Theoretical p-value"))) +
    ggplot2::ylab(expression(paste("Experimental p-value"))) +
    ggplot2::ggtitle(plot_title) +
    ggplot2::theme_bw() +
    ggplot2::theme(
      legend.position = c(0.44, 0.89),
      legend.background = ggplot2::element_rect(fill = "transparent", colour = NA),
      legend.title = ggplot2::element_blank(),
      panel.grid = ggplot2::element_blank(),
      strip.background = ggplot2::element_blank(),
      panel.border = ggplot2::element_blank(),
      axis.line = ggplot2::element_line(),
      plot.title = ggplot2::element_text(hjust = 0.5)
    ) +
    ggplot2::guides(colour = ggplot2::guide_legend(override.aes = list(alpha = 1))) +
    (if (!is.null(p_hline)) ggplot2::geom_hline(yintercept = p_hline, linetype = "dashed") else NULL)

  p_val
}

# Fig D helper
tacoAna3_make_figD_df <- function(gmm_df, bbj_Gvec, para = 1) {
  gmmbar <- 0.05 / mean(bbj_Gvec) * para
  z_threshold <- stats::qnorm(1 - gmmbar / 2)
  gmm_df$highlight <- ifelse(abs(gmm_df$zscorerep) > z_threshold, "red", "#4B9CD3")
  list(gmm_df = gmm_df, z_threshold = z_threshold)
}
