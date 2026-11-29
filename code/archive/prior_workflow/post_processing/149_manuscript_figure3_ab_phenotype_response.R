#!/usr/bin/env Rscript

required_packages <- c("readr", "dplyr", "ggplot2", "patchwork", "scales")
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
  smooth_col <- function(col) {
    x <- df$tmax_f
    y <- df[[col]]
    keep <- is.finite(x) & is.finite(y)
    if (sum(keep) < 8L) return(y)
    fit <- stats::loess(y[keep] ~ x[keep], span = span, degree = 2, family = "symmetric")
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
  df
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

curve_source <- read_required(file.path(figure_dir, "figure3_multinomial_phenotype_model_source.csv"))
if (nrow(curve_source) == 0) {
  stop("Figure 3 curve source is empty. Run code/post_processing/134_manuscript_figure3_multinomial_phenotype_model.R first.", call. = FALSE)
}

curve_plot_df <- curve_source |>
  dplyr::filter(.data$phenotype %in% phenotype_order) |>
  dplyr::mutate(
    phenotype = factor(.data$phenotype, levels = phenotype_order),
    phenotype_label = phenotype_labels[as.character(.data$phenotype)],
    tmax_f = .data$tmax_mean_c * 9 / 5 + 32
  ) |>
  dplyr::group_by(.data$phenotype) |>
  dplyr::group_modify(~ smooth_probability_curve(.x)) |>
  dplyr::ungroup()

ribbon_plot <- curve_plot_df |>
  dplyr::filter(
    is.finite(.data$predicted_probability_low_smooth),
    is.finite(.data$predicted_probability_high_smooth)
  )

y_limits <- range(
  c(
    curve_plot_df$predicted_probability_smooth,
    ribbon_plot$predicted_probability_low_smooth,
    ribbon_plot$predicted_probability_high_smooth
  ),
  na.rm = TRUE
)
y_min <- max(0, floor((y_limits[[1]] - 0.025) * 20) / 20)
y_max <- min(1, ceiling((y_limits[[2]] + 0.025) * 20) / 20)
x_limits_f <- range(curve_plot_df$tmax_f, na.rm = TRUE)
x_breaks_f <- seq(floor(x_limits_f[[1]] / 20) * 20, ceiling(x_limits_f[[2]] / 20) * 20, by = 20)

panel_a <- ggplot2::ggplot() +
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
    data = curve_plot_df,
    ggplot2::aes(
      x = .data$tmax_f,
      y = .data$predicted_probability_smooth,
      color = .data$phenotype
    ),
    linewidth = 1.35
  ) +
  ggplot2::scale_color_manual(values = phenotype_colors, breaks = phenotype_order, labels = phenotype_labels, name = NULL) +
  ggplot2::scale_fill_manual(values = phenotype_colors, breaks = phenotype_order, labels = phenotype_labels, name = NULL, guide = "none") +
  ggplot2::scale_x_continuous(breaks = x_breaks_f, limits = x_limits_f, expand = ggplot2::expansion(mult = c(0, 0))) +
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
  ggplot2::theme_classic(base_size = 13.2) +
  ggplot2::theme(
    plot.title = ggplot2::element_text(face = "bold", size = 15),
    legend.position = "bottom",
    legend.text = ggplot2::element_text(size = 11),
    legend.key.width = grid::unit(1.2, "cm"),
    axis.title = ggplot2::element_text(face = "bold", color = "grey10"),
    axis.text = ggplot2::element_text(color = "grey15"),
    plot.margin = ggplot2::margin(8, 12, 8, 8)
  )

cif_pooled_path <- file.path(pooled_dir, "pooled_ohca_icu_competing_risk_awake_extubated_72h_cif_curves.csv")
cif_site_path <- file.path(pooled_dir, "all_site_ohca_icu_competing_risk_awake_extubated_72h_cif_curves.csv")
cif_pooled <- read_required(cif_pooled_path)
cif_site <- read_required(cif_site_path)

if (!all(c("cif_low", "cif_high") %in% names(cif_pooled))) {
  cif_pooled <- cif_pooled |>
    dplyr::mutate(
      cif_low = pmax(0, .data$cif - 1.96 * .data$standard_error),
      cif_high = pmin(1, .data$cif + 1.96 * .data$standard_error)
    )
}

cif_event_order <- c("Awake/extubated", "Death before awake/extubated")
cif_event_labels <- c(
  "Awake/extubated" = "Extubated by 72h",
  "Death before awake/extubated" = "Death within 72h"
)
quartile_levels <- c("Q1 coolest", "Q2", "Q3", "Q4 hottest")
quartile_colors <- c(
  "Q1 coolest" = "#335c67",
  "Q2" = "#8f7a2f",
  "Q3" = "#c06c3e",
  "Q4 hottest" = "#9b2f37"
)

cif_quartile <- cif_pooled |>
  dplyr::filter(
    .data$stratification == "Admission Tmax quartile",
    .data$event_type %in% cif_event_order
  ) |>
  dplyr::mutate(
    event_type = factor(.data$event_type, levels = cif_event_order),
    stratum = factor(.data$stratum, levels = quartile_levels)
  )

cif_quartile_site <- cif_site |>
  dplyr::filter(
    .data$stratification == "Admission Tmax quartile",
    .data$event_type %in% cif_event_order
  ) |>
  dplyr::mutate(
    event_type = factor(.data$event_type, levels = cif_event_order),
    stratum = factor(.data$stratum, levels = quartile_levels)
  )

if (nrow(cif_quartile) == 0) {
  stop("Could not find pooled CIF curves stratified by admission Tmax quartile.", call. = FALSE)
}

quartile_labels <- c(
  "Q1 coolest" = "Q1",
  "Q2" = "Q2",
  "Q3" = "Q3",
  "Q4 hottest" = "Q4"
)
if (all(c("stratum_min_temp_c", "stratum_max_temp_c") %in% names(cif_quartile))) {
  quartile_label_df <- cif_quartile |>
    dplyr::group_by(.data$stratum) |>
    dplyr::summarise(
      min_f = min(.data$stratum_min_temp_c, na.rm = TRUE) * 9 / 5 + 32,
      max_f = max(.data$stratum_max_temp_c, na.rm = TRUE) * 9 / 5 + 32,
      .groups = "drop"
    ) |>
    dplyr::mutate(
      stratum_short = dplyr::case_when(
        .data$stratum == "Q1 coolest" ~ "Q1",
        .data$stratum == "Q4 hottest" ~ "Q4",
        TRUE ~ as.character(.data$stratum)
      ),
      label = sprintf("%s (range %.0f to %.0f °F)", .data$stratum_short, .data$min_f, .data$max_f)
    )
  quartile_labels <- stats::setNames(quartile_label_df$label, as.character(quartile_label_df$stratum))
}

readr::write_csv(cif_quartile, file.path(figure_dir, "figure3_ab_cif_by_tmax_quartile_source.csv"))

cif_y_max <- max(cif_quartile$cif_high, na.rm = TRUE)
cif_y_limit <- min(0.65, max(0.35, ceiling((cif_y_max + 0.035) * 20) / 20))

panel_b <- ggplot2::ggplot() +
  ggplot2::geom_step(
    data = cif_quartile_site,
    ggplot2::aes(
      x = .data$time_hours,
      y = .data$cif,
      group = interaction(.data$site_name, .data$stratum)
    ),
    color = "grey72",
    linewidth = 0.5,
    alpha = 0.55
  ) +
  ggplot2::geom_step(
    data = cif_quartile,
    ggplot2::aes(x = .data$time_hours, y = .data$cif, color = .data$stratum),
    linewidth = 1.05
  ) +
  ggplot2::facet_wrap(
    ggplot2::vars(.data$event_type),
    nrow = 1,
    labeller = ggplot2::as_labeller(cif_event_labels)
  ) +
  ggplot2::scale_color_manual(values = quartile_colors, labels = quartile_labels, drop = FALSE, name = "Site-specific admission Tmax quartile") +
  ggplot2::scale_x_continuous(
    breaks = seq(0, 72, by = 24),
    limits = c(0, 72),
    expand = ggplot2::expansion(mult = c(0, 0))
  ) +
  ggplot2::scale_y_continuous(
    labels = scales::percent_format(accuracy = 1),
    limits = c(0, cif_y_limit),
    expand = ggplot2::expansion(mult = c(0, 0.04))
  ) +
  ggplot2::labs(
    title = "Cumulative incidence by admission Tmax quartile",
    x = "Hours since ICU admission",
    y = "Cumulative incidence"
  ) +
  ggplot2::theme_classic(base_size = 13.2) +
  ggplot2::theme(
    plot.title = ggplot2::element_text(face = "bold", size = 15),
    axis.title = ggplot2::element_text(face = "bold", color = "grey10"),
    axis.text = ggplot2::element_text(color = "grey15"),
    strip.background = ggplot2::element_rect(fill = "grey93", color = "grey35", linewidth = 0.5),
    strip.text = ggplot2::element_text(face = "bold", color = "grey12", size = 12.5),
    panel.border = ggplot2::element_rect(color = "grey35", fill = NA, linewidth = 0.5),
    panel.spacing.x = grid::unit(1.5, "lines"),
    legend.position = "bottom",
    legend.title = ggplot2::element_text(face = "bold", size = 11),
    legend.text = ggplot2::element_text(size = 10.5),
    legend.key.width = grid::unit(1.2, "cm"),
    plot.margin = ggplot2::margin(8, 12, 8, 8)
  )

figure3_ab <- panel_a / panel_b +
  patchwork::plot_layout(heights = c(0.48, 0.52), guides = "keep") +
  patchwork::plot_annotation(tag_levels = "A") &
  ggplot2::theme(
    plot.tag = ggplot2::element_text(face = "bold", size = 16),
    legend.position = "bottom"
  )

png_path <- file.path(figure_dir, "figure3_phenotype_response_ab.png")
pdf_path <- file.path(figure_dir, "figure3_phenotype_response_ab.pdf")
ggplot2::ggsave(png_path, figure3_ab, width = 12.0, height = 10.4, dpi = 600)
ggplot2::ggsave(pdf_path, figure3_ab, width = 12.0, height = 10.4)

message("Wrote Figure 3 AB plot to ", png_path, " and ", pdf_path)
