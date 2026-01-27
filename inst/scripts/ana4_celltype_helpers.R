## Helper functions for the ana4_celltype vignette.

`%>%` <- dplyr::`%>%`

tacoAna4_lighten <- function(col, amount = 0.30) {
  colorspace::lighten(col, amount)
}

tacoAna4_darken <- function(col, amount = 0.20) {
  colorspace::darken(col, amount)
}

# Fig A
tacoAna4_bar_plot_concat_with_gaps <- function(sumlist,
                                               celltypes = c("Monocytes", "Bcell", "TcellCD4", "TcellCD8"),
                                               celltype_colors = c(
                                                 TcellCD8 = "#377EB8",
                                                 TcellCD4 = "#4DAF4A",
                                                 Bcell = "#E41A1C",
                                                 Monocytes = "#984EA3"
                                               )) {
  parts <- lapply(celltypes, function(ct) {
    if (!ct %in% names(sumlist)) {
      return(NULL)
    }
    df <- sumlist[[ct]]
    stopifnot(all(c("grex0", "gmm") %in% colnames(df)))

    trait <- rownames(df)
    ord <- order(-as.numeric(df$gmm))
    trait <- trait[ord]

    grex0 <- as.numeric(df$grex0)[ord]
    gmm <- as.numeric(df$gmm)[ord]
    inc <- pmax(gmm - grex0, 0)

    data.frame(
      x_id = rep(paste(trait, ct, sep = "|||"), 2),
      trait = rep(trait, 2),
      celltype = ct,
      methods = rep(c("grex0", "gmm"), each = length(trait)),
      value = c(grex0, inc),
      linevalue = c(grex0, gmm),
      stringsAsFactors = FALSE
    )
  })
  parts <- Filter(Negate(is.null), parts)
  stopifnot(length(parts) > 0)

  gaps <- paste0(".gap", seq_len(length(parts) - 1))
  x_levels <- unlist(lapply(seq_along(parts), function(i) {
    ids <- unique(parts[[i]]$x_id)
    if (i < length(parts)) c(ids, gaps[i]) else ids
  }))

  dat <- do.call(rbind, parts)

  ## keep identical factor order as reference
  dat$methods <- factor(dat$methods, levels = c("gmm", "grex0"))
  dat$x_id <- factor(dat$x_id, levels = x_levels)

  line_data <- dplyr::summarise(
    dplyr::group_by(dat, x_id, trait, celltype, methods),
    linevalue = sum(linevalue),
    .groups = "drop"
  )

  x_lab_fun <- function(lv) {
    ifelse(grepl("^\\.gap", lv), "", sub("\\|\\|\\|.*$", "", lv))
  }

  cell_bounds <- dplyr::bind_rows(lapply(seq_along(parts), function(i) {
    ids <- unique(parts[[i]]$x_id)
    data.frame(
      celltype = unique(parts[[i]]$celltype),
      xmin = which(levels(dat$x_id) %in% ids)[1] - 0.4,
      xmax = rev(which(levels(dat$x_id) %in% ids))[1] + 0.4
    )
  }))

  shade_df <- expand.grid(
    celltype = names(celltype_colors),
    methods = c("gmm", "grex0"),
    stringsAsFactors = FALSE
  )
  shade_df$key <- paste(shade_df$celltype, shade_df$methods, sep = "_")
  shade_df$color <- mapply(function(ct, m) {
    base_col <- celltype_colors[[ct]]
    if (m == "gmm") tacoAna4_lighten(base_col, 0.30) else tacoAna4_darken(base_col, 0.20)
  }, shade_df$celltype, shade_df$methods)
  shade_map <- setNames(shade_df$color, shade_df$key)

  p <- ggplot2::ggplot(
    dat,
    ggplot2::aes(
      x = x_id,
      y = value,
      fill = interaction(celltype, methods, sep = "_"),
      color = interaction(celltype, methods, sep = "_")
    )
  ) +
    ggplot2::geom_bar(stat = "identity", alpha = 0.7) +
    ggplot2::geom_line(
      data = line_data,
      ggplot2::aes(
        y = linevalue,
        group = interaction(celltype, methods, sep = "_"),
        linetype = methods
      ),
      size = 1.5, na.rm = TRUE
    ) +
    ggplot2::geom_point(
      data = line_data,
      ggplot2::aes(y = linevalue, shape = methods),
      size = 4, na.rm = TRUE
    ) +
    ggplot2::scale_fill_manual(values = shade_map, name = "Celltype VS Method", guide = "none") +
    ggplot2::scale_color_manual(values = shade_map, name = "Celltype VS Method", guide = "none") +
    ggplot2::scale_linetype_manual(
      values = c("gmm" = "solid", "grex0" = "dashed"),
      name = "Method",
      labels = c("gmm" = "TACO", "grex0" = expression("TACO (" * rho[alpha] * " = 0)"))
    ) +
    ggplot2::scale_shape_manual(
      values = c("gmm" = 16, "grex0" = 17),
      name = "Method",
      labels = c("gmm" = "TACO", "grex0" = expression("TACO (" * rho[alpha] * " = 0)"))
    ) +
    ggplot2::scale_x_discrete(labels = x_lab_fun, drop = FALSE) +
    ggplot2::labs(x = "Traits", y = "Number of significant genes") +
    ggplot2::theme_classic() +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
      legend.title = ggplot2::element_text(),
      legend.text = ggplot2::element_text()
    ) +
    ggplot2::guides(color = "none")

  y_top <- max(line_data$linevalue, na.rm = TRUE) * 1.06
  for (i in seq_len(nrow(cell_bounds))) {
    ct <- cell_bounds$celltype[i]
    col <- if (ct %in% names(celltype_colors)) celltype_colors[[ct]] else "black"
    p <- p +
      ggplot2::annotate("segment",
        x = cell_bounds$xmin[i], xend = cell_bounds$xmax[i],
        y = y_top, yend = y_top,
        colour = col, size = 1.5
      ) +
      ggplot2::annotate("text",
        x = mean(c(cell_bounds$xmin[i], cell_bounds$xmax[i])),
        y = y_top * 1.05,
        label = ct, colour = col, size = 6
      )
  }

  p
}

# Fig B
tacoAna4_plot_heatmap_corr <- function(sumlist, cell_types = c("Monocytes", "Bcell", "TcellCD4", "TcellCD8")) {
  df <- purrr::map_dfr(cell_types, function(ct) {
    tmp <- sumlist[[ct]]
    tibble::tibble(
      trait = rownames(tmp),
      cell_type = ct,
      corr_grex = tmp$corrgrex
    )
  })

  ordered_traits <- df %>%
    dplyr::group_by(trait) %>%
    dplyr::summarise(avg_corr = mean(corr_grex, na.rm = TRUE), .groups = "drop") %>%
    dplyr::arrange(dplyr::desc(avg_corr)) %>%
    dplyr::pull(trait)

  grid <- df %>%
    tidyr::complete(cell_type = cell_types, trait = ordered_traits) %>%
    dplyr::mutate(
      trait = factor(trait, levels = ordered_traits),
      cell_type = factor(cell_type, levels = cell_types)
    )

  ggplot2::ggplot(grid, ggplot2::aes(x = cell_type, y = trait, fill = corr_grex)) +
    ggplot2::geom_tile(color = "grey90") +
    ggplot2::scale_fill_gradient2(
      low = "#2166ac", mid = "white", high = "#E41A1C",
      midpoint = 0, na.value = NA,
      name = expression("" * rho[alpha] * "")
    ) +
    ggplot2::geom_segment(
      data = dplyr::filter(grid, is.na(corr_grex)),
      ggplot2::aes(
        x = as.numeric(cell_type) - 0.5,
        xend = as.numeric(cell_type) + 0.5,
        y = as.numeric(trait) - 0.5,
        yend = as.numeric(trait) + 0.5
      ),
      color = "red", size = 1.2
    ) +
    ggplot2::labs(x = "Cell types", y = "Traits") +
    ggplot2::theme_classic(base_size = 12) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 20, hjust = 1),
      text = ggplot2::element_text(size = 20),
      axis.title = ggplot2::element_text(size = 20)
    )
}

# Fig C
tacoAna4_plot_upset_counts <- function(datapair) {
  df_gmm <- tibble::tibble(
    trait = rep(datapair$trait, lengths(datapair$gmm)),
    eqtl = rep(datapair$eqtl, lengths(datapair$gmm)),
    gene = unlist(datapair$gmm),
    source = "gmm"
  )
  df_grex0 <- tibble::tibble(
    trait = rep(datapair$trait, lengths(datapair$grex0)),
    eqtl = rep(datapair$eqtl, lengths(datapair$grex0)),
    gene = unlist(datapair$grex0),
    source = "grex0"
  )

  eqtls <- c("Monocytes", "Bcell", "TcellCD4", "TcellCD8")
  combos <- unlist(
    lapply(seq_along(eqtls), function(i) utils::combn(eqtls, i, simplify = FALSE)),
    recursive = FALSE
  )
  combo_names <- sapply(combos, paste, collapse = " & ")

  counts_gmm_by_trait <- df_gmm %>%
    dplyr::group_by(trait, gene) %>%
    dplyr::summarise(combo = paste(sort(unique(eqtl)), collapse = " & "), .groups = "drop") %>%
    dplyr::group_by(trait, combo) %>%
    dplyr::summarise(n = dplyr::n(), .groups = "drop")
  counts_grex0_by_trait <- df_grex0 %>%
    dplyr::group_by(trait, gene) %>%
    dplyr::summarise(combo = paste(sort(unique(eqtl)), collapse = " & "), .groups = "drop") %>%
    dplyr::group_by(trait, combo) %>%
    dplyr::summarise(n = dplyr::n(), .groups = "drop")

  counts_gmm <- counts_gmm_by_trait %>%
    dplyr::group_by(combo) %>%
    dplyr::summarise(total = sum(n), .groups = "drop") %>%
    tibble::deframe()
  counts_grex0 <- counts_grex0_by_trait %>%
    dplyr::group_by(combo) %>%
    dplyr::summarise(total = sum(n), .groups = "drop") %>%
    tibble::deframe()

  counts_gmm <- as.vector(counts_gmm[combo_names])
  counts_gmm[is.na(counts_gmm)] <- 0
  counts_grex0 <- as.vector(counts_grex0[combo_names])
  counts_grex0[is.na(counts_grex0)] <- 0

  df_wide <- tibble::tibble(
    intersection = combo_names,
    gmm = counts_gmm,
    grex0 = counts_grex0
  )

  order_by_gmm <- df_wide %>%
    dplyr::arrange(dplyr::desc(gmm)) %>%
    dplyr::pull(intersection)

  df_top <- df_wide %>%
    tidyr::pivot_longer(c(gmm, grex0), names_to = "method", values_to = "count") %>%
    dplyr::mutate(intersection = factor(intersection, levels = order_by_gmm))

  p_top <- ggplot2::ggplot(df_top, ggplot2::aes(intersection, count, fill = method, color = method)) +
    ggplot2::geom_col(position = ggplot2::position_dodge(0.9), width = 0.8) +
    ggplot2::scale_color_manual(values = c(grex0 = "#377EB8", gmm = "#E41A1C")) +
    ggplot2::scale_fill_manual(values = c(grex0 = grDevices::adjustcolor("#377EB8", alpha.f = 0.7), gmm = grDevices::adjustcolor("#E41A1C", alpha.f = 0.7))) +
    ggplot2::labs(x = NULL, y = "Number of genes") +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_blank(),
      axis.ticks.x = ggplot2::element_line(),
      axis.title.x = ggplot2::element_blank(),
      axis.text.y = ggplot2::element_text(),
      axis.ticks.y = ggplot2::element_line(),
      axis.title.y = ggplot2::element_text(),
      legend.position = "none",
      axis.line.y = ggplot2::element_line(),
      text = ggplot2::element_text(size = 20),
      axis.title = ggplot2::element_text(size = 20)
    )

  order_eqtl <- c("TcellCD8", "TcellCD4", "Bcell", "Monocytes")
  df_marginal <- df_wide %>%
    tidyr::pivot_longer(c(gmm, grex0), names_to = "method", values_to = "count") %>%
    tidyr::separate_rows(intersection, sep = " & ") %>%
    dplyr::group_by(intersection, method) %>%
    dplyr::summarise(count = sum(count), .groups = "drop") %>%
    dplyr::mutate(
      intersection = factor(intersection, levels = order_eqtl),
      method = factor(method, levels = c("grex0", "gmm"))
    )

  p_right <- ggplot2::ggplot(df_marginal, ggplot2::aes(count, intersection, fill = method, color = method)) +
    ggplot2::geom_col(position = ggplot2::position_dodge(0.9), width = 0.8) +
    ggplot2::scale_fill_manual(
      name = "Method",
      values = c(grex0 = grDevices::adjustcolor("#377EB8", alpha.f = 0.7), gmm = grDevices::adjustcolor("#E41A1C", alpha.f = 0.7)),
      breaks = c("grex0", "gmm"),
      labels = c(expression("TACO (" * rho[alpha] * " = 0)"), "TACO")
    ) +
    ggplot2::scale_color_manual(
      name = "Method",
      values = c(grex0 = "#377EB8", gmm = "#E41A1C"),
      breaks = c("grex0", "gmm"),
      labels = c(expression("TACO (" * rho[alpha] * " = 0)"), "TACO")
    ) +
    ggplot2::labs(x = "Marginal gene count", y = NULL) +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(),
      axis.ticks.x = ggplot2::element_line(),
      axis.title.x = ggplot2::element_text(),
      axis.text.y = ggplot2::element_blank(),
      axis.ticks.y = ggplot2::element_line(),
      axis.title.y = ggplot2::element_blank(),
      legend.position = "right",
      legend.title = ggplot2::element_blank(),
      axis.line.x = ggplot2::element_line(),
      text = ggplot2::element_text(size = 20),
      axis.title = ggplot2::element_text(size = 20)
    )

  df_mem <- tibble::tibble(intersection = order_by_gmm) %>%
    dplyr::mutate(members = stringr::str_split(intersection, " & ")) %>%
    tidyr::unnest_longer(members) %>%
    dplyr::rename(set = members) %>%
    dplyr::mutate(membership = 1L) %>%
    tidyr::complete(intersection, set = eqtls, fill = list(membership = 0L)) %>%
    dplyr::mutate(
      intersection = factor(intersection, levels = order_by_gmm),
      set = factor(set, levels = order_eqtl)
    )

  p_mid <- ggplot2::ggplot(df_mem, ggplot2::aes(intersection, set)) +
    ggplot2::geom_point(
      data = dplyr::filter(df_mem, membership == 1),
      size = 4, shape = 21, fill = "black"
    ) +
    ggplot2::geom_path(
      data = dplyr::filter(df_mem, membership == 1),
      ggplot2::aes(group = intersection),
      color = "grey50", size = 1.5
    ) +
    ggplot2::labs(x = "", y = "Cell types") +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      axis.text.y = ggplot2::element_text(angle = 45, hjust = 1),
      axis.text.x = ggplot2::element_blank(),
      axis.ticks.x = ggplot2::element_blank(),
      axis.title.x = ggplot2::element_blank(),
      legend.position = "none",
      axis.line.x = ggplot2::element_line(),
      axis.line.y = ggplot2::element_line(),
      text = ggplot2::element_text(size = 20),
      axis.title = ggplot2::element_text(size = 20)
    )

  (p_top + patchwork::plot_spacer() + patchwork::plot_layout(widths = c(3, 1))) /
    (p_mid + p_right + patchwork::plot_layout(widths = c(3, 1))) +
    patchwork::plot_layout(heights = c(1, 2))
}

# Fig D
tacoAna4_plot_traits_long_gap <- function(trait_order = NULL, gap = 2, datapair, outgene, genepair = NULL) {
  df_gmm <- tibble::tibble(
    trait = rep(datapair$trait, lengths(datapair$gmm)),
    eqtl = rep(datapair$eqtl, lengths(datapair$gmm)),
    gene = unlist(datapair$gmm),
    source = "gmm"
  ) %>%
    dplyr::filter(!gene %in% outgene)

  df_grex0 <- tibble::tibble(
    trait = rep(datapair$trait, lengths(datapair$grex0)),
    eqtl = rep(datapair$eqtl, lengths(datapair$grex0)),
    gene = unlist(datapair$grex0),
    source = "grex0"
  ) %>%
    dplyr::filter(!gene %in% outgene)

  df_long <- dplyr::bind_rows(df_gmm, df_grex0) %>%
    dplyr::mutate(.rowid = dplyr::row_number()) %>%
    dplyr::distinct(trait, eqtl, gene, source, .keep_all = TRUE)

  df_status <- df_long %>%
    dplyr::count(trait, eqtl, gene, source) %>%
    tidyr::pivot_wider(names_from = source, values_from = n, values_fill = list(n = 0)) %>%
    dplyr::mutate(status = dplyr::case_when(
      gmm > 0 & grex0 > 0 ~ "both",
      gmm > 0 & grex0 == 0 ~ "gmm_only",
      grex0 > 0 & gmm == 0 ~ "grex0_only"
    )) %>%
    dplyr::select(trait, eqtl, gene, status)

  gene_order_tbl <- df_long %>%
    dplyr::group_by(trait, gene) %>%
    dplyr::summarise(first_row = min(.rowid), .groups = "drop") %>%
    dplyr::arrange(trait, first_row) %>%
    dplyr::group_by(trait) %>%
    dplyr::mutate(y_index = dplyr::row_number()) %>%
    dplyr::ungroup()

  if (is.null(trait_order)) {
    trait_order <- df_long %>%
      dplyr::distinct(trait, .rowid) %>%
      dplyr::arrange(.rowid) %>%
      dplyr::pull(trait)
  }
  gene_order_tbl <- gene_order_tbl %>% dplyr::mutate(trait = factor(trait, levels = trait_order))

  trait_sizes <- gene_order_tbl %>%
    dplyr::count(trait, name = "n_genes") %>%
    dplyr::arrange(trait) %>%
    dplyr::mutate(offset = dplyr::lag(cumsum(n_genes + gap), default = 0L))

  gene_order_tbl <- gene_order_tbl %>%
    dplyr::left_join(dplyr::select(trait_sizes, trait, offset), by = "trait") %>%
    dplyr::mutate(y = offset + y_index)

  eqtl_levels <- c("Monocytes", "Bcell", "TcellCD4", "TcellCD8")
  df_plot <- df_status %>%
    dplyr::left_join(dplyr::select(gene_order_tbl, trait, gene, y), by = c("trait", "gene")) %>%
    dplyr::mutate(
      eqtl = factor(eqtl, levels = eqtl_levels),
      status = factor(status, levels = c("gmm_only", "grex0_only", "both"))
    )

  ann <- gene_order_tbl %>%
    dplyr::group_by(trait) %>%
    dplyr::summarise(
      y_min = min(y) - 0.5,
      y_max = max(y) + 0.5,
      y_mid = (min(y) + max(y)) / 2,
      .groups = "drop"
    )

  n_x <- length(eqtl_levels)
  x_line <- n_x + 0.6
  x_label <- n_x + 0.9

  ggplot2::ggplot(df_plot, ggplot2::aes(x = eqtl, y = y, fill = status)) +
    ggplot2::geom_tile(color = "grey80", size = 0.3) +
    ggplot2::scale_fill_manual(
      values = c(gmm_only = "#E41A1C", grex0_only = "#377EB8", both = "#FEFFD9"),
      labels = c("TACO only", expression("TACO (" * rho[alpha] * " = 0) only"), "Both"),
      drop = FALSE
    ) +
    ggplot2::scale_y_continuous(
      breaks = gene_order_tbl$y,
      labels = gene_order_tbl$gene,
      expand = ggplot2::expansion(mult = c(0, 0))
    ) +
    ggplot2::scale_x_discrete(expand = ggplot2::expansion(mult = c(0, 0.25))) +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 20, hjust = 1),
      axis.title = ggplot2::element_blank(),
      panel.grid = ggplot2::element_blank(),
      plot.margin = ggplot2::margin(10, 120, 10, 10)
    ) +
    ggplot2::labs(x = NULL, y = NULL, title = NULL, fill = NULL) +
    ggplot2::annotate("segment", x = x_line, xend = x_line, y = ann$y_min, yend = ann$y_max) +
    ggplot2::annotate(
      "text",
      x = x_label,
      y = ann$y_mid,
      label = ann$trait,
      hjust = 0, vjust = 0.5, size = 6, color = "grey20"
    ) +
    ggplot2::coord_cartesian(clip = "off")
}

# Fig E
tacoAna4_plot_threshold_bar <- function(detaillist, sample_type = "Mono", threshold_max = 100) {
  df_long <- purrr::imap_dfr(detaillist, ~ {
    .x %>%
      tibble::rownames_to_column("sample") %>%
      dplyr::mutate(celltype = .y)
  }) %>%
    dplyr::filter(sample == sample_type) %>%
    tidyr::pivot_longer(
      cols = dplyr::matches("^(gmm|grex0)_"),
      names_to = "var", values_to = "value"
    ) %>%
    dplyr::mutate(
      method = dplyr::if_else(stringr::str_starts(var, "gmm_"), "gmm", "grex0"),
      threshold = as.numeric(stringr::str_remove(var, "^(gmm|grex0)_"))
    ) %>%
    dplyr::filter(threshold <= threshold_max) %>%
    dplyr::arrange(celltype, method, threshold) %>%
    dplyr::group_by(celltype, method) %>%
    dplyr::mutate(diff_value = value - dplyr::lag(value, default = 0)) %>%
    dplyr::ungroup() %>%
    dplyr::select(celltype, method, threshold, var, value = diff_value)

  gmm_levels <- df_long %>%
    dplyr::filter(method == "gmm") %>%
    dplyr::distinct(var, threshold) %>%
    dplyr::arrange(dplyr::desc(threshold)) %>%
    dplyr::pull(var)

  grex_levels <- df_long %>%
    dplyr::filter(method == "grex0") %>%
    dplyr::distinct(var, threshold) %>%
    dplyr::arrange(dplyr::desc(threshold)) %>%
    dplyr::pull(var)

  grex_cols_vec <- grDevices::colorRampPalette(c("#8da5b9", "#096ab9"))(length(grex_levels))
  gmm_cols_vec <- grDevices::colorRampPalette(c("#e8a7a8", "#e20f12"))(length(gmm_levels))

  names(gmm_cols_vec) <- gmm_levels
  names(grex_cols_vec) <- grex_levels

  gmm_labels <- paste0("Bonf. * ", stringr::str_remove(gmm_levels, "gmm_"))
  grex_labels <- paste0("Bonf. * ", stringr::str_remove(grex_levels, "grex0_"))

  df_long <- df_long %>%
    dplyr::mutate(var = factor(var, levels = c(gmm_levels, grex_levels)))

  cell_levels <- c("Monocytes", "Bcell", "TcellCD4", "TcellCD8")
  df_long <- df_long %>%
    dplyr::mutate(
      cell_idx = as.integer(factor(celltype, levels = cell_levels)),
      x = cell_idx + dplyr::if_else(method == "gmm", -0.20, 0.20)
    )

  gmm1_df <- purrr::imap_dfr(detaillist, ~ {
    tibble::tibble(celltype = .y, value = .x[sample_type, "gmm_1", drop = TRUE])
  }) %>%
    dplyr::mutate(cell_idx = as.integer(factor(celltype, levels = cell_levels)), x = cell_idx - 0.20)

  grex1_df <- purrr::imap_dfr(detaillist, ~ {
    tibble::tibble(celltype = .y, value = .x[sample_type, "grex0_1", drop = TRUE])
  }) %>%
    dplyr::mutate(cell_idx = as.integer(factor(celltype, levels = cell_levels)), x = cell_idx + 0.20)

  bar_width <- 0.36
  ggplot2::ggplot() +
    ggplot2::geom_col(
      data = dplyr::filter(df_long, method == "gmm"),
      ggplot2::aes(x = x, y = value, fill = var),
      width = bar_width, alpha = 0.9, color = NA
    ) +
    ggplot2::scale_fill_manual(
      name = "TACO",
      values = gmm_cols_vec,
      breaks = gmm_levels,
      labels = gmm_labels
    ) +
    ggnewscale::new_scale_fill() +
    ggplot2::geom_col(
      data = dplyr::filter(df_long, method == "grex0"),
      ggplot2::aes(x = x, y = value, fill = var),
      width = bar_width, alpha = 0.9, color = NA
    ) +
    ggplot2::scale_fill_manual(
      name = expression("TACO (" * rho[alpha] * " = 0)"),
      values = grex_cols_vec,
      breaks = grex_levels,
      labels = grex_labels
    ) +
    ggplot2::geom_segment(
      data = gmm1_df,
      ggplot2::aes(x = x - bar_width / 2, xend = x + bar_width / 2, y = value, yend = value),
      inherit.aes = FALSE, color = "black", linewidth = 0.6
    ) +
    ggplot2::geom_segment(
      data = grex1_df,
      ggplot2::aes(x = x - bar_width / 2, xend = x + bar_width / 2, y = value, yend = value),
      inherit.aes = FALSE, color = "black", linewidth = 0.6
    ) +
    ggplot2::scale_x_continuous(
      breaks = seq_along(cell_levels),
      labels = cell_levels,
      expand = ggplot2::expansion(mult = c(0.05, 0.05))
    ) +
    ggplot2::labs(
      title = sample_type,
      x = "celltype",
      y = "Number of significant genes across thresholds"
    ) +
    ggplot2::theme_classic(base_size = 12) +
    ggplot2::theme(
      panel.grid.major.x = ggplot2::element_blank(),
      legend.key.height = grid::unit(4, "mm"),
      legend.position = "right",
      axis.title.x = ggplot2::element_blank()
    )
}
