#!/usr/bin/env Rscript

required_packages <- c("readr", "dplyr", "ggplot2", "ragg")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages) > 0) {
  stop("Missing required packages: ", paste(missing_packages, collapse = ", "), call. = FALSE)
}

repo_root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
pooled_dir <- file.path(repo_root, "output", "final", "federated_pooled")
figure_dir <- file.path(repo_root, "output", "final", "manuscript_figures")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

fmt_rr <- function(rr, low, high) sprintf("%.2f (%.2f, %.2f)", rr, low, high)
fmt_i2 <- function(x) ifelse(is.finite(x), paste0(round(x), "%"), "")
smooth_log_curve <- function(df, cols = c("rr", "rr_low", "rr_high"), span = 0.22) {
  out <- df
  x <- out$tmax_mean_c
  for (col in cols) {
    y <- out[[col]]
    keep <- is.finite(x) & is.finite(y) & y > 0
    if (sum(keep) < 8L) next
    fit <- stats::loess(log(y[keep]) ~ x[keep], span = span, degree = 2, family = "symmetric")
    pred <- stats::predict(fit, newdata = data.frame(x = x))
    out[[col]] <- ifelse(is.finite(pred), exp(pred), y)
  }
  out
}

all_site_path <- file.path(pooled_dir, "all_site_dlnm_curves.csv")
all_site_estimate_path <- file.path(pooled_dir, "all_site_dlnm_estimates.csv")
pooled_curve_path <- file.path(pooled_dir, "pooled_dlnm_random_effects_curves.csv")
ratio_path <- file.path(pooled_dir, "pooled_dlnm_ratio_results.csv")
if (!file.exists(all_site_path) || !file.exists(all_site_estimate_path) || !file.exists(pooled_curve_path) || !file.exists(ratio_path)) {
  stop("Missing pooled case-crossover inputs. Run post-processing poolers first.", call. = FALSE)
}

all_site <- readr::read_csv(all_site_path, show_col_types = FALSE)
all_site_estimates <- readr::read_csv(all_site_estimate_path, show_col_types = FALSE)
pooled_curves <- readr::read_csv(pooled_curve_path, show_col_types = FALSE)
ratios <- readr::read_csv(ratio_path, show_col_types = FALSE)

mrt_curve_filter <- function(df) {
  df |>
    dplyr::filter(
      .data$export_family == "case_crossover_dlnm",
      .data$stratum == "Overall",
      .data$model == "sensitivity_mrt_reference",
      .data$reference_type == "mrt"
    )
}

site_curve <- mrt_curve_filter(all_site) |>
  dplyr::mutate(
    rr = dplyr::coalesce(.data$cumulative_rr, exp(.data$log_rr)),
    site_name = as.character(.data$site_name)
  )
pooled_curve <- mrt_curve_filter(pooled_curves) |>
  dplyr::arrange(.data$tmax_mean_c)
mrt_reference <- all_site_estimates |>
  dplyr::filter(
    .data$export_family == "case_crossover_dlnm",
    .data$stratum == "Overall",
    .data$model == "sensitivity_mrt_reference",
    .data$reference_type == "mrt",
    .data$estimable %in% TRUE,
    is.finite(.data$reference_temp_c),
    is.finite(.data$n_case_events),
    .data$n_case_events > 0
  ) |>
  dplyr::summarise(
    reference_temp_c = stats::weighted.mean(.data$reference_temp_c, .data$n_case_events),
    reference_temp_f = .data$reference_temp_c * 9 / 5 + 32,
    k_sites = dplyr::n_distinct(.data$site_name),
    n_case_events = sum(.data$n_case_events),
    reference_definition = "event-weighted mean of site-specific MRTs",
    .groups = "drop"
  )
readr::write_csv(mrt_reference, file.path(figure_dir, "case_crossover_mrt_reference_temperature_source.csv"))

if (nrow(site_curve) == 0 || nrow(pooled_curve) == 0) {
  stop("Could not find MRT-referenced case-crossover DLNM curves.", call. = FALSE)
}

EDGE_TRIM_F <- 2
edge_trim_c <- EDGE_TRIM_F * 5 / 9
x_limits_c <- c(-20 + edge_trim_c, 38 - edge_trim_c)
fahrenheit_breaks <- seq(0, 100, by = 20)
x_breaks_c <- (fahrenheit_breaks - 32) * 5 / 9
site_curve <- site_curve |>
  dplyr::filter(.data$tmax_mean_c >= x_limits_c[[1]], .data$tmax_mean_c <= x_limits_c[[2]])
pooled_curve <- pooled_curve |>
  dplyr::filter(.data$tmax_mean_c >= x_limits_c[[1]], .data$tmax_mean_c <= x_limits_c[[2]])
pooled_curve_raw <- pooled_curve
pooled_curve <- smooth_log_curve(pooled_curve_raw)

curve_source <- dplyr::bind_rows(
  site_curve |>
    dplyr::transmute(
      curve_type = "site",
      site_name,
      tmax_mean_c,
      tmax_f = .data$tmax_mean_c * 9 / 5 + 32,
      rr,
      rr_low = NA_real_,
      rr_high = NA_real_,
      k_sites = NA_real_
    ),
  pooled_curve |>
    dplyr::transmute(
      curve_type = "pooled_smoothed",
      site_name = "Pooled",
      tmax_mean_c,
      tmax_f = .data$tmax_mean_c * 9 / 5 + 32,
      rr,
      rr_low,
      rr_high,
      k_sites
    ),
  pooled_curve_raw |>
    dplyr::transmute(
      curve_type = "pooled_raw",
      site_name = "Pooled",
      tmax_mean_c,
      tmax_f = .data$tmax_mean_c * 9 / 5 + 32,
      rr,
      rr_low,
      rr_high,
      k_sites
    )
)
readr::write_csv(curve_source, file.path(figure_dir, "case_crossover_mrt_dlnm_curve_source.csv"))

curve_y_max <- max(4, max(pooled_curve$rr_high, na.rm = TRUE) * 1.08)
curve_plot <- ggplot2::ggplot() +
  ggplot2::geom_hline(yintercept = 1, color = "grey35", linewidth = 0.45, linetype = "dashed") +
  ggplot2::geom_vline(
    data = mrt_reference,
    ggplot2::aes(xintercept = .data$reference_temp_c),
    color = "#6f4e7c",
    linewidth = 0.55,
    linetype = "dotted",
    alpha = 0.9
  ) +
  ggplot2::geom_line(
    data = site_curve,
    ggplot2::aes(x = .data$tmax_mean_c, y = .data$rr, group = .data$site_name),
    color = "grey67",
    linewidth = 0.55,
    alpha = 0.45
  ) +
  ggplot2::geom_ribbon(
    data = pooled_curve,
    ggplot2::aes(x = .data$tmax_mean_c, ymin = .data$rr_low, ymax = .data$rr_high),
    fill = "#6f4e7c",
    alpha = 0.18
  ) +
  ggplot2::geom_line(
    data = pooled_curve,
    ggplot2::aes(x = .data$tmax_mean_c, y = .data$rr),
    color = "#6f4e7c",
    linewidth = 1.35
  ) +
  ggplot2::geom_point(
    data = mrt_reference,
    ggplot2::aes(x = .data$reference_temp_c, y = 1),
    color = "#6f4e7c",
    fill = "white",
    shape = 21,
    stroke = 1.1,
    size = 3
  ) +
  ggplot2::scale_x_continuous(
    breaks = x_breaks_c,
    labels = fahrenheit_breaks,
    expand = ggplot2::expansion(mult = c(0.01, 0.02))
  ) +
  ggplot2::scale_y_log10(
    breaks = c(0.5, 0.75, 1, 1.5, 2, 3, 4, 6),
    labels = c("0.5", "0.75", "1", "1.5", "2", "3", "4", "6"),
    expand = ggplot2::expansion(mult = c(0.03, 0.08))
  ) +
  ggplot2::coord_cartesian(xlim = x_limits_c, ylim = c(0.5, curve_y_max)) +
  ggplot2::labs(
    title = "MRT-referenced time-stratified case-crossover DLNM",
    x = "Daily maximum temperature (°F)",
    y = "Cumulative relative risk"
  ) +
  ggplot2::theme_classic(base_size = 12) +
  ggplot2::theme(
    plot.title = ggplot2::element_text(face = "bold", size = 14),
    axis.title = ggplot2::element_text(face = "bold"),
    axis.text = ggplot2::element_text(color = "grey15"),
    axis.line = ggplot2::element_line(color = "grey15"),
    axis.ticks = ggplot2::element_line(color = "grey15"),
    plot.margin = ggplot2::margin(12, 16, 12, 12)
  )

curve_png <- file.path(figure_dir, "case_crossover_mrt_dlnm_curve.png")
curve_pdf <- file.path(figure_dir, "case_crossover_mrt_dlnm_curve.pdf")
ggplot2::ggsave(curve_png, curve_plot, width = 7.4, height = 5.2, dpi = 600, device = ragg::agg_png)
ggplot2::ggsave(curve_pdf, curve_plot, width = 7.4, height = 5.2, device = grDevices::cairo_pdf)

overall <- ratios |>
  dplyr::filter(
    .data$analysis == "case_crossover_dlnm",
    .data$stratum == "Overall",
    .data$model == "sensitivity_mrt_reference",
    .data$contrast == "mrt-referenced cumulative effect"
  )

strata <- ratios |>
  dplyr::filter(
    .data$analysis == "case_crossover_dlnm",
    .data$stratum != "Overall",
    .data$model == "stratified_mrt_reference",
    .data$contrast == "mrt-referenced cumulative effect"
  )

forest <- dplyr::bind_rows(overall, strata) |>
  dplyr::mutate(
    group = dplyr::case_when(
      .data$stratum == "Overall" ~ "Overall",
      .data$stratum %in% c("Male", "Female") ~ "Sex",
      .data$stratum %in% c("<65", ">=65") ~ "Age",
      .data$stratum %in% c("Black", "Non-Black") ~ "Race",
      .data$stratum %in% c("Hispanic", "Non-Hispanic") ~ "Ethnicity",
      TRUE ~ "Other"
    ),
    label = dplyr::case_when(
      .data$stratum == "<65" ~ "<65 years",
      .data$stratum == ">=65" ~ ">=65 years",
      TRUE ~ .data$stratum
    ),
    row_order = dplyr::case_when(
      .data$stratum == "Overall" ~ 1,
      .data$stratum == "Male" ~ 3,
      .data$stratum == "Female" ~ 4,
      .data$stratum == "<65" ~ 6,
      .data$stratum == ">=65" ~ 7,
      .data$stratum == "Black" ~ 9,
      .data$stratum == "Non-Black" ~ 10,
      .data$stratum == "Hispanic" ~ 12,
      .data$stratum == "Non-Hispanic" ~ 13,
      TRUE ~ 99
    ),
    rr_label = fmt_rr(.data$ratio, .data$ratio_low, .data$ratio_high),
    rr_label_plot = sprintf("%.2f\n(%.2f, %.2f)", .data$ratio, .data$ratio_low, .data$ratio_high),
    i2_label = fmt_i2(.data$i2),
    group = factor(.data$group, levels = c("Overall", "Sex", "Age", "Race", "Ethnicity"))
  ) |>
  dplyr::arrange(.data$row_order)

if (nrow(forest) == 0) {
  stop("Could not find MRT-referenced stratified pooled estimates.", call. = FALSE)
}

forest <- forest |>
  dplyr::mutate(
    label = factor(.data$label, levels = unique(.data$label)),
    section = factor(as.character(.data$group), levels = c("Overall", "Sex", "Age", "Race", "Ethnicity")),
    label_y = .data$ratio_high * 1.08
  )

y_min <- min(0.75, min(forest$ratio_low, na.rm = TRUE) * 0.85)
y_max <- max(8, max(forest$label_y, na.rm = TRUE) * 1.18)

forest_source <- forest |>
  dplyr::select(
    group,
    stratum,
    ratio,
    ratio_low,
    ratio_high,
    rr_label,
    k_sites,
    i2,
    i2_label,
    tau2
  )
readr::write_csv(forest_source, file.path(figure_dir, "case_crossover_mrt_stratified_forest_source.csv"))

forest_plot <- ggplot2::ggplot(forest, ggplot2::aes(x = .data$label, y = .data$ratio)) +
  ggplot2::geom_hline(yintercept = 1, linetype = "dashed", linewidth = 0.5, color = "grey35") +
  ggplot2::geom_linerange(
    ggplot2::aes(ymin = .data$ratio_low, ymax = .data$ratio_high),
    linewidth = 0.85,
    color = "grey20"
  ) +
  ggplot2::geom_point(size = 3.1, color = "#3b2645") +
  ggplot2::geom_text(
    ggplot2::aes(y = .data$label_y, label = .data$rr_label_plot),
    hjust = 0.5,
    vjust = 0,
    color = "grey12",
    size = 2.85,
    lineheight = 0.9,
    show.legend = FALSE
  ) +
  ggplot2::facet_grid(. ~ section, scales = "free_x", space = "free_x") +
  ggplot2::scale_y_log10(
    breaks = c(0.75, 1, 1.5, 2, 3, 4, 6, 8, 12, 16),
    labels = c("0.75", "1", "1.5", "2", "3", "4", "6", "8", "12", "16"),
    limits = c(y_min, y_max),
    expand = ggplot2::expansion(mult = c(0.03, 0.12))
  ) +
  ggplot2::labs(
    title = "MRT-referenced stratified heat-OHCA associations",
    x = NULL,
    y = "Cumulative relative risk"
  ) +
  ggplot2::theme_classic(base_size = 11.5) +
  ggplot2::theme(
    plot.title = ggplot2::element_text(face = "bold", size = 14),
    axis.title.y = ggplot2::element_text(face = "bold"),
    axis.text = ggplot2::element_text(color = "grey15"),
    axis.text.x = ggplot2::element_text(angle = 30, hjust = 1),
    strip.background = ggplot2::element_rect(fill = "grey92", color = "grey65", linewidth = 0.5),
    strip.text = ggplot2::element_text(face = "bold", color = "grey12"),
    panel.spacing.x = grid::unit(0.5, "lines"),
    plot.margin = ggplot2::margin(12, 18, 12, 12)
  ) +
  ggplot2::coord_cartesian(clip = "off")

forest_png <- file.path(figure_dir, "case_crossover_mrt_stratified_forest.png")
forest_pdf <- file.path(figure_dir, "case_crossover_mrt_stratified_forest.pdf")
ggplot2::ggsave(forest_png, forest_plot, width = 8.6, height = 5.2, dpi = 600, device = ragg::agg_png)
ggplot2::ggsave(forest_pdf, forest_plot, width = 8.6, height = 5.2, device = grDevices::cairo_pdf)

message("Wrote MRT case-crossover figures to ", curve_png, " and ", forest_png)
