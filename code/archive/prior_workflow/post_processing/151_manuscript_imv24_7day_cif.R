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

pooled <- read_required(file.path(pooled_dir, "pooled_ohca_icu_imv24_time_to_event_cif_curves.csv"))
site <- read_required(file.path(pooled_dir, "all_site_ohca_icu_imv24_time_to_event_cif_curves.csv"))

event_levels <- c("Successful extubation", "Death/hospice discharge", "Tracheostomy")
quartile_levels <- c("Q1 coolest", "Q2", "Q3", "Q4 hottest")
quartile_colors <- c(
  "Q1 coolest" = "#335C67",
  "Q2" = "#8A7A22",
  "Q3" = "#C56B3B",
  "Q4 hottest" = "#A92E3A"
)

make_quartile_labels <- function(df) {
  if (!all(c("stratum_min_temp_c", "stratum_max_temp_c") %in% names(df))) {
    return(stats::setNames(sub(" .*", "", quartile_levels), quartile_levels))
  }

  ranges <- df |>
    dplyr::filter(.data$stratification == "Admission Tmax quartile") |>
    dplyr::group_by(.data$stratum, .data$stratum_order) |>
    dplyr::summarise(
      min_f = min(.data$stratum_min_temp_c, na.rm = TRUE) * 9 / 5 + 32,
      max_f = max(.data$stratum_max_temp_c, na.rm = TRUE) * 9 / 5 + 32,
      .groups = "drop"
    ) |>
    dplyr::arrange(.data$stratum_order) |>
    dplyr::mutate(label = paste0(
      sub(" .*", "", .data$stratum),
      " (range ",
      round(.data$min_f), " to ", round(.data$max_f), " °F)"
    ))

  labels <- stats::setNames(ranges$label, ranges$stratum)
  labels[quartile_levels]
}

quartile_labels <- make_quartile_labels(pooled)
quartile_labels[is.na(quartile_labels)] <- names(quartile_labels)[is.na(quartile_labels)]

plot_pooled <- pooled |>
  dplyr::filter(
    .data$stratification == "Admission Tmax quartile",
    .data$time_days <= 7,
    .data$event_type %in% event_levels
  ) |>
  dplyr::mutate(
    stratum = factor(.data$stratum, levels = quartile_levels),
    event_type = factor(.data$event_type, levels = event_levels)
  )

plot_site <- site |>
  dplyr::filter(
    .data$stratification == "Admission Tmax quartile",
    .data$time_days <= 7,
    .data$event_type %in% event_levels
  ) |>
  dplyr::mutate(
    stratum = factor(.data$stratum, levels = quartile_levels),
    event_type = factor(.data$event_type, levels = event_levels)
  )

if (nrow(plot_pooled) == 0) {
  stop("No pooled IMV24 CIF rows found for admission Tmax quartiles through 7 days.", call. = FALSE)
}

source_path <- file.path(figure_dir, "imv24_7day_cif_by_tmax_quartile_source.csv")
site_source_path <- file.path(figure_dir, "imv24_7day_cif_by_tmax_quartile_site_source.csv")
readr::write_csv(plot_pooled, source_path)
readr::write_csv(plot_site, site_source_path)

y_limit <- max(plot_pooled$cif_high, plot_site$cif, na.rm = TRUE)
y_limit <- min(1, max(0.4, ceiling((y_limit + 0.04) * 20) / 20))

fig <- ggplot2::ggplot() +
  ggplot2::geom_step(
    data = plot_site,
    ggplot2::aes(
      x = .data$time_days,
      y = .data$cif,
      group = interaction(.data$site_name, .data$stratum)
    ),
    color = "grey72",
    linewidth = 0.38,
    alpha = 0.7
  ) +
  ggplot2::geom_ribbon(
    data = plot_pooled,
    ggplot2::aes(
      x = .data$time_days,
      ymin = .data$cif_low,
      ymax = .data$cif_high,
      fill = .data$stratum
    ),
    alpha = 0.12,
    color = NA
  ) +
  ggplot2::geom_step(
    data = plot_pooled,
    ggplot2::aes(x = .data$time_days, y = .data$cif, color = .data$stratum),
    linewidth = 1.05
  ) +
  ggplot2::facet_wrap(ggplot2::vars(.data$event_type), ncol = 3) +
  ggplot2::scale_color_manual(values = quartile_colors, labels = quartile_labels, drop = FALSE, name = "Admission Tmax quartile") +
  ggplot2::scale_fill_manual(values = quartile_colors, labels = quartile_labels, drop = FALSE, guide = "none") +
  ggplot2::scale_x_continuous(
    breaks = 0:7,
    limits = c(0, 7),
    expand = ggplot2::expansion(mult = c(0.005, 0.01))
  ) +
  ggplot2::scale_y_continuous(
    labels = scales::label_percent(accuracy = 1),
    limits = c(0, y_limit),
    expand = ggplot2::expansion(mult = c(0, 0.02))
  ) +
  ggplot2::labs(
    x = "Days since ICU hour 24 landmark",
    y = "Cumulative incidence"
  ) +
  ggplot2::theme_classic(base_size = 13) +
  ggplot2::theme(
    legend.position = "bottom",
    legend.title = ggplot2::element_text(face = "bold"),
    legend.text = ggplot2::element_text(size = 11),
    strip.background = ggplot2::element_rect(fill = "grey92", color = "grey35", linewidth = 0.5),
    strip.text = ggplot2::element_text(face = "bold", color = "grey12"),
    axis.title = ggplot2::element_text(face = "bold"),
    axis.text = ggplot2::element_text(color = "grey12"),
    panel.spacing.x = grid::unit(1.0, "lines"),
    plot.margin = ggplot2::margin(8, 12, 8, 8)
  )

png_path <- file.path(figure_dir, "imv24_7day_cif_by_tmax_quartile.png")
pdf_path <- file.path(figure_dir, "imv24_7day_cif_by_tmax_quartile.pdf")
ggplot2::ggsave(png_path, fig, width = 12.0, height = 5.4, dpi = 600)
ggplot2::ggsave(pdf_path, fig, width = 12.0, height = 5.4)

message("Wrote IMV24 7-day CIF figure to ", png_path, " and ", pdf_path)
