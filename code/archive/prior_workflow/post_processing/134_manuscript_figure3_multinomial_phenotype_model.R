#!/usr/bin/env Rscript

required_packages <- c("readr", "dplyr", "ggplot2", "scales")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages) > 0) {
  stop("Missing required packages: ", paste(missing_packages, collapse = ", "), call. = FALSE)
}

repo_root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
pooled_dir <- file.path(repo_root, "output", "final", "federated_pooled")
figure_dir <- file.path(repo_root, "output", "final", "manuscript_figures")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

read_required <- function(path) {
  if (!file.exists(path)) stop("Missing required file: ", path, call. = FALSE)
  readr::read_csv(path, show_col_types = FALSE)
}

smooth_probability_curve <- function(df, span = 0.32) {
  df <- df[order(df$tmax_f), , drop = FALSE]
  keep <- is.finite(df$tmax_f) & is.finite(df$predicted_probability)
  df$predicted_probability_smooth <- df$predicted_probability
  if (sum(keep) >= 8L) {
    smooth_col <- function(col) {
      x <- df$tmax_f
      y <- df[[col]]
      keep_col <- is.finite(x) & is.finite(y)
      if (sum(keep_col) < 8L) return(y)
      fit <- stats::loess(
        y[keep_col] ~ x[keep_col],
        span = span,
        degree = 2,
        family = "symmetric"
      )
      pred <- stats::predict(fit, newdata = data.frame(x = x))
      pmin(pmax(pred, 0), 1)
    }
    df$predicted_probability_smooth <- smooth_col("predicted_probability")
    if ("predicted_probability_low" %in% names(df)) {
      df$predicted_probability_low_smooth <- smooth_col("predicted_probability_low")
    }
    if ("predicted_probability_high" %in% names(df)) {
      df$predicted_probability_high_smooth <- smooth_col("predicted_probability_high")
    }
  }
  df
}

site_path <- file.path(pooled_dir, "all_site_ohca_icu_72h_phenotype_assignment_temperature_curve_interpolated.csv")
pooled_path <- file.path(pooled_dir, "pooled_ohca_icu_72h_phenotype_assignment_temperature_curve.csv")
summary_path <- file.path(pooled_dir, "pooled_ohca_icu_72h_phenotype_summary.csv")

site_curves <- read_required(site_path)
pooled_curves <- read_required(pooled_path)
phenotype_summary <- read_required(summary_path)

target_model <- "phenotype_assignment_temperature_humidity_demographics"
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

modeled_counts <- phenotype_summary |>
  dplyr::filter(.data$phenotype %in% phenotype_order) |>
  dplyr::mutate(
    phenotype = factor(.data$phenotype, levels = phenotype_order),
    phenotype_label = phenotype_labels[as.character(.data$phenotype)]
  )
facet_labels <- phenotype_labels

site_plot <- site_curves |>
  dplyr::filter(.data$model == target_model, .data$phenotype %in% phenotype_order) |>
  dplyr::mutate(
    phenotype = factor(.data$phenotype, levels = phenotype_order),
    phenotype_label = phenotype_labels[as.character(.data$phenotype)]
  )

pooled_plot <- pooled_curves |>
  dplyr::filter(.data$model == target_model, .data$phenotype %in% phenotype_order) |>
  dplyr::mutate(
    phenotype = factor(.data$phenotype, levels = phenotype_order),
    phenotype_label = phenotype_labels[as.character(.data$phenotype)]
  ) |>
  dplyr::left_join(
    modeled_counts |> dplyr::select("phenotype", phenotype_n = "n", phenotype_pct = "pct"),
    by = "phenotype"
  )

if (nrow(site_plot) == 0 || nrow(pooled_plot) == 0) {
  stop("Could not find primary pooled multinomial phenotype temperature curves.", call. = FALSE)
}

source_table <- pooled_plot |>
  dplyr::select(
    "model",
    "curve_type",
    "phenotype",
    "phenotype_label",
    "tmax_mean_c",
    "predicted_probability",
    dplyr::any_of(c("predicted_probability_low", "predicted_probability_high", "probability_ci_method", "probability_ci_simulations")),
    "k_sites",
    "pooled_n",
    "phenotype_n",
    "phenotype_pct"
  )
readr::write_csv(source_table, file.path(figure_dir, "figure3_multinomial_phenotype_model_source.csv"))

pooled_plot <- pooled_plot |>
  dplyr::mutate(tmax_f = .data$tmax_mean_c * 9 / 5 + 32) |>
  dplyr::group_by(.data$phenotype) |>
  dplyr::group_modify(~ smooth_probability_curve(.x)) |>
  dplyr::ungroup()
x_limits_f <- range(pooled_plot$tmax_f, na.rm = TRUE)
x_breaks_f <- seq(
  floor(x_limits_f[[1]] / 20) * 20,
  ceiling(x_limits_f[[2]] / 20) * 20,
  by = 20
)
if (all(c("predicted_probability_low_smooth", "predicted_probability_high_smooth") %in% names(pooled_plot))) {
  ribbon_plot <- pooled_plot |>
    dplyr::filter(
      is.finite(.data$predicted_probability_low_smooth),
      is.finite(.data$predicted_probability_high_smooth)
    )
} else {
  ribbon_plot <- pooled_plot[0, , drop = FALSE]
  ribbon_plot$predicted_probability_low_smooth <- numeric()
  ribbon_plot$predicted_probability_high_smooth <- numeric()
}

y_limits <- range(
  c(
    pooled_plot$predicted_probability_smooth,
    ribbon_plot$predicted_probability_low_smooth,
    ribbon_plot$predicted_probability_high_smooth
  ),
  na.rm = TRUE
)
y_padding <- 0.025
y_min <- max(0, floor((y_limits[[1]] - y_padding) * 20) / 20)
y_max <- min(1, ceiling((y_limits[[2]] + y_padding) * 20) / 20)

figure3 <- ggplot2::ggplot() +
  ggplot2::geom_ribbon(
    data = ribbon_plot,
    ggplot2::aes(
      x = .data$tmax_f,
      ymin = .data$predicted_probability_low_smooth,
      ymax = .data$predicted_probability_high_smooth,
      fill = .data$phenotype
    ),
    alpha = 0.09,
    color = NA
  ) +
  ggplot2::geom_line(
    data = pooled_plot,
    ggplot2::aes(
      x = .data$tmax_f,
      y = .data$predicted_probability_smooth,
      color = .data$phenotype
    ),
    linewidth = 1.65
  ) +
  ggplot2::scale_color_manual(
    values = phenotype_colors,
    breaks = phenotype_order,
    labels = phenotype_labels,
    name = NULL
  ) +
  ggplot2::scale_fill_manual(
    values = phenotype_colors,
    breaks = phenotype_order,
    labels = phenotype_labels,
    name = NULL,
    guide = "none"
  ) +
  ggplot2::scale_x_continuous(
    breaks = x_breaks_f,
    limits = x_limits_f,
    expand = ggplot2::expansion(mult = c(0, 0))
  ) +
  ggplot2::scale_y_continuous(
    labels = scales::percent_format(accuracy = 1),
    breaks = seq(y_min, y_max, by = 0.05),
    expand = ggplot2::expansion(mult = c(0.02, 0.08))
  ) +
  ggplot2::coord_cartesian(ylim = c(y_min, y_max)) +
  ggplot2::labs(
    title = "72-hour OHCA ICU outcomes",
    x = "Admission-day Tmax, °F",
    y = "Predicted outcome probability"
  ) +
  ggplot2::theme_classic(base_size = 14.5) +
  ggplot2::theme(
    plot.title = ggplot2::element_text(face = "bold", size = 18),
    legend.position = "bottom",
    legend.text = ggplot2::element_text(size = 12),
    legend.key.width = grid::unit(1.3, "cm"),
    axis.title = ggplot2::element_text(color = "grey10"),
    axis.text = ggplot2::element_text(color = "grey15"),
    axis.line = ggplot2::element_line(color = "black", linewidth = 0.6),
    axis.ticks = ggplot2::element_line(color = "black", linewidth = 0.55),
    axis.ticks.length = grid::unit(0.12, "cm"),
    panel.grid.major = ggplot2::element_blank(),
    panel.grid.minor = ggplot2::element_blank(),
    plot.margin = ggplot2::margin(12, 16, 12, 12)
  )

png_path <- file.path(figure_dir, "figure3_multinomial_phenotype_model.png")
pdf_path <- file.path(figure_dir, "figure3_multinomial_phenotype_model.pdf")
ggplot2::ggsave(png_path, figure3, width = 10.8, height = 7.0, dpi = 600)
ggplot2::ggsave(pdf_path, figure3, width = 10.8, height = 7.0)

message("Wrote multinomial phenotype model figures to ", png_path, " and ", pdf_path)
