#!/usr/bin/env Rscript

required_packages <- c("readr", "dplyr", "ggplot2")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages) > 0) {
  stop("Missing required packages: ", paste(missing_packages, collapse = ", "), call. = FALSE)
}

repo_root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
figure_dir <- file.path(repo_root, "output", "final", "manuscript_figures")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

source_path <- file.path(figure_dir, "figure3_multinomial_phenotype_model_source.csv")
if (!file.exists(source_path)) {
  stop("Missing Figure 3 phenotype curve source: ", source_path, call. = FALSE)
}

phenotype_order <- c(
  "alive_no_imv",
  "regained_consciousness_extubated",
  "limited_brain_function",
  "anoxic_brain_injury"
)
phenotype_labels <- c(
  alive_no_imv = "No IMV in first 72h",
  regained_consciousness_extubated = "Extubated by 72h",
  limited_brain_function = "On IMV at 72h",
  anoxic_brain_injury = "Death within 72h"
)
phenotype_colors <- c(
  alive_no_imv = "#80B1D3",
  regained_consciousness_extubated = "#8DD3C7",
  limited_brain_function = "#FDB462",
  anoxic_brain_injury = "#FB8072"
)

get_prob <- function(df, temp_c) {
  stats::approx(
    x = df$tmax_mean_c,
    y = df$predicted_probability,
    xout = temp_c,
    rule = 2
  )$y
}

curve_source <- readr::read_csv(source_path, show_col_types = FALSE)
reference_temp_f <- 67
reference_temp_c <- (reference_temp_f - 32) * 5 / 9
contrast_temps <- data.frame(
  contrast = c("90th percentile", "95th percentile", "99th percentile"),
  tmax_c = c(33.0, 34.0, 36.5),
  offset = c(-0.23, 0, 0.23),
  stringsAsFactors = FALSE
)

plot_df <- curve_source |>
  dplyr::filter(.data$phenotype %in% phenotype_order) |>
  dplyr::mutate(phenotype = factor(.data$phenotype, levels = phenotype_order)) |>
  dplyr::group_by(.data$phenotype) |>
  dplyr::group_modify(function(.x, .y) {
    ref_prob <- get_prob(.x, reference_temp_c)
    out <- contrast_temps |>
      dplyr::mutate(
        phenotype_label = phenotype_labels[as.character(.y$phenotype)],
        ref_tmax_f = reference_temp_f,
        tmax_f = .data$tmax_c * 9 / 5 + 32,
        reference_probability = ref_prob,
        contrast_probability = vapply(.data$tmax_c, function(z) get_prob(.x, z), numeric(1)),
        pp_change = 100 * (.data$contrast_probability - .data$reference_probability)
      )
    out
  }) |>
  dplyr::ungroup() |>
  dplyr::mutate(
    phenotype_label = factor(.data$phenotype_label, levels = rev(phenotype_labels[phenotype_order])),
    phenotype_y = as.numeric(.data$phenotype_label),
    contrast = factor(.data$contrast, levels = c("90th percentile", "95th percentile", "99th percentile")),
    contrast_x = as.numeric(.data$contrast),
    contrast_label = sprintf("%s (%.0f °F)", .data$contrast, .data$tmax_f),
    pp_label = sprintf("%+.1f pp", .data$pp_change)
  )

readr::write_csv(plot_df, file.path(figure_dir, "figure3_phenotype_probability_contrast_source.csv"))

fill_lim <- ceiling(max(abs(plot_df$pp_change), na.rm = TRUE))
row_markers <- plot_df |>
  dplyr::distinct(.data$phenotype, .data$phenotype_label, .data$phenotype_y)

figure3b <- ggplot2::ggplot(plot_df) +
  ggplot2::geom_tile(
    ggplot2::aes(x = .data$contrast_x, y = .data$phenotype_y, fill = .data$pp_change),
    width = 0.92,
    height = 0.78,
    color = "white",
    linewidth = 0.8
  ) +
  ggplot2::geom_point(
    data = row_markers,
    ggplot2::aes(x = 0.42, y = .data$phenotype_y, color = .data$phenotype),
    inherit.aes = FALSE,
    shape = 15,
    size = 4.6
  ) +
  ggplot2::geom_text(
    ggplot2::aes(x = .data$contrast_x, y = .data$phenotype_y, label = .data$pp_label),
    color = "grey12",
    fontface = "bold",
    size = 3.25,
    show.legend = FALSE
  ) +
  ggplot2::scale_color_manual(values = phenotype_colors, guide = "none") +
  ggplot2::scale_fill_gradient2(
    low = "#3B6EA8",
    mid = "white",
    high = "#B8423E",
    midpoint = 0,
    limits = c(-fill_lim, fill_lim),
    breaks = seq(-fill_lim, fill_lim, by = 2),
    labels = function(x) paste0(ifelse(x > 0, "+", ""), x, " pp"),
    name = "Change"
  ) +
  ggplot2::scale_x_continuous(
    breaks = sort(unique(plot_df$contrast_x)),
    labels = plot_df |>
      dplyr::arrange(.data$contrast_x) |>
      dplyr::distinct(.data$contrast_x, .data$contrast_label) |>
      dplyr::pull(.data$contrast_label),
    limits = c(0.25, 3.55),
    expand = ggplot2::expansion(mult = c(0, 0))
  ) +
  ggplot2::scale_y_continuous(
    breaks = seq_along(levels(plot_df$phenotype_label)),
    labels = levels(plot_df$phenotype_label),
    expand = ggplot2::expansion(mult = c(0.08, 0.08))
  ) +
  ggplot2::labs(
    title = "High-temperature contrasts",
    x = NULL,
    y = NULL
  ) +
  ggplot2::theme_classic(base_size = 12) +
  ggplot2::theme(
    plot.title = ggplot2::element_text(face = "bold", size = 14, margin = ggplot2::margin(b = 8)),
    axis.text = ggplot2::element_text(color = "grey15"),
    axis.text.x = ggplot2::element_text(face = "bold"),
    axis.line = ggplot2::element_blank(),
    axis.ticks = ggplot2::element_blank(),
    legend.position = "bottom",
    legend.text = ggplot2::element_text(size = 10.5),
    legend.title = ggplot2::element_text(face = "bold", size = 10.5),
    plot.margin = ggplot2::margin(16, 24, 12, 12)
  )

png_path <- file.path(figure_dir, "figure3_phenotype_probability_contrast.png")
pdf_path <- file.path(figure_dir, "figure3_phenotype_probability_contrast.pdf")
ggplot2::ggsave(png_path, figure3b, width = 8.6, height = 4.8, dpi = 600)
ggplot2::ggsave(pdf_path, figure3b, width = 8.6, height = 4.8)

message("Wrote Figure 3B contrast plot to ", png_path, " and ", pdf_path)
