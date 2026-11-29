#!/usr/bin/env Rscript

required_packages <- c("readr", "dplyr", "ggplot2", "patchwork", "scales")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages) > 0) {
  stop("Missing required packages: ", paste(missing_packages, collapse = ", "), call. = FALSE)
}

repo_root <- normalizePath(file.path(getwd()), winslash = "/", mustWork = TRUE)
export_dir <- file.path(repo_root, "output", "final", "federated_exports")
pooled_dir <- file.path(repo_root, "output", "final", "federated_pooled")
figure_dir <- file.path(repo_root, "output", "final", "manuscript_figures")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

read_required <- function(file_name) {
  path <- file.path(pooled_dir, file_name)
  if (!file.exists(path)) stop("Missing required pooled file: ", path, call. = FALSE)
  readr::read_csv(path, show_col_types = FALSE)
}

fmt_rr <- function(rr, low, high) sprintf("%.2f (%.2f, %.2f)", rr, low, high)
fmt_i2 <- function(x) ifelse(is.finite(x), paste0(round(x), "%"), "")

read_bind <- function(pattern) {
  files <- list.files(export_dir, pattern = pattern, full.names = TRUE)
  if (length(files) == 0) return(data.frame())
  dplyr::bind_rows(lapply(files, readr::read_csv, show_col_types = FALSE))
}

pool_der_simonian_laird <- function(est, se) {
  keep <- is.finite(est) & is.finite(se) & se > 0
  est <- est[keep]
  se <- se[keep]
  k <- length(est)
  if (k == 0) return(NULL)
  vi <- pmax(se^2, .Machine$double.eps)
  wi <- 1 / vi
  fixed <- sum(wi * est) / sum(wi)
  q <- sum(wi * (est - fixed)^2)
  c_val <- sum(wi) - sum(wi^2) / sum(wi)
  tau2 <- if (k > 1) max(0, (q - (k - 1)) / c_val) else 0
  w_re <- 1 / (vi + tau2)
  pooled <- sum(w_re * est) / sum(w_re)
  pooled_se <- sqrt(1 / sum(w_re))
  data.frame(
    k_sites = k,
    log_rr = pooled,
    log_rr_se = pooled_se,
    rr = exp(pooled),
    rr_low = exp(pooled - 1.96 * pooled_se),
    rr_high = exp(pooled + 1.96 * pooled_se),
    tau2 = tau2,
    q = q,
    i2 = ifelse(k > 1 & q > (k - 1) & q > 0, 100 * (q - (k - 1)) / q, 0),
    stringsAsFactors = FALSE
  )
}

pool_by <- function(df, group_cols, estimate_col = "log_rr", se_col = "log_rr_se") {
  groups <- unique(df[, group_cols, drop = FALSE])
  rows <- vector("list", nrow(groups))
  for (i in seq_len(nrow(groups))) {
    g <- groups[i, , drop = FALSE]
    keep <- rep(TRUE, nrow(df))
    for (col in group_cols) keep <- keep & df[[col]] == g[[col]]
    pooled <- pool_der_simonian_laird(df[[estimate_col]][keep], df[[se_col]][keep])
    if (is.null(pooled)) next
    rows[[i]] <- cbind(g, pooled, stringsAsFactors = FALSE)
  }
  dplyr::bind_rows(rows)
}

all_site_curves <- read_required("all_site_dlnm_curves.csv")
pooled_curves <- read_required("pooled_dlnm_random_effects_curves.csv")
pooled_ratios <- read_required("pooled_dlnm_ratio_results.csv")
pooled_results <- read_required("pooled_dlnm_random_effects_results.csv")
all_site_estimates <- read_required("all_site_dlnm_estimates.csv")

rate_curve_site <- all_site_curves |>
  dplyr::filter(
    .data$export_family == "rate_dlnm",
    .data$stratum == "Overall",
    .data$model == "rate_median_humidity_adjusted",
    .data$reference_type == "median"
  ) |>
  dplyr::mutate(rr = dplyr::coalesce(.data$cumulative_rate_ratio, .data$cumulative_rr, exp(.data$log_rr)))

rate_site_weights <- all_site_estimates |>
  dplyr::filter(
    .data$export_family == "rate_dlnm",
    .data$stratum == "Overall",
    .data$model == "rate_median_humidity_adjusted",
    .data$reference_type == "median"
  ) |>
  dplyr::select("site_name", "n_ohca") |>
  dplyr::distinct() |>
  dplyr::mutate(
    site_alpha = scales::rescale(.data$n_ohca, to = c(0.25, 0.82), from = range(.data$n_ohca, na.rm = TRUE))
  )

rate_curve_site <- rate_curve_site |>
  dplyr::left_join(rate_site_weights, by = "site_name") |>
  dplyr::mutate(site_alpha = dplyr::coalesce(.data$site_alpha, 0.55))

median_reference <- all_site_estimates |>
  dplyr::filter(
    .data$export_family == "rate_dlnm",
    .data$stratum == "Overall",
    .data$model == "rate_median_humidity_adjusted",
    .data$reference_type == "median",
    is.finite(.data$reference_temp_c),
    is.finite(.data$n_ohca),
    .data$n_ohca > 0
  ) |>
  dplyr::summarise(
    reference_temp_c = stats::weighted.mean(.data$reference_temp_c, .data$n_ohca),
    reference_temp_f = .data$reference_temp_c * 9 / 5 + 32,
    k_sites = dplyr::n_distinct(.data$site_name),
    n_ohca = sum(.data$n_ohca),
    .groups = "drop"
  )

rate_curve_pooled <- pooled_curves |>
  dplyr::filter(
    .data$export_family == "rate_dlnm",
    .data$stratum == "Overall",
    .data$model == "rate_median_humidity_adjusted",
    .data$reference_type == "median"
  ) |>
  dplyr::arrange(.data$tmax_mean_c)

if (nrow(rate_curve_site) == 0 || nrow(rate_curve_pooled) == 0) {
  stop("Could not find pooled rate DLNM median-reference humidity-adjusted curves.", call. = FALSE)
}

EDGE_TRIM_F <- 2
edge_trim_c <- EDGE_TRIM_F * 5 / 9
x_limits_c <- c(-20 + edge_trim_c, 38 - edge_trim_c)
fahrenheit_breaks <- seq(0, 100, by = 20)
x_breaks_c <- (fahrenheit_breaks - 32) * 5 / 9
rate_curve_site <- rate_curve_site |>
  dplyr::filter(.data$tmax_mean_c >= x_limits_c[[1]], .data$tmax_mean_c <= x_limits_c[[2]])
rate_curve_pooled <- rate_curve_pooled |>
  dplyr::filter(.data$tmax_mean_c >= x_limits_c[[1]], .data$tmax_mean_c <= x_limits_c[[2]])

readr::write_csv(rate_curve_pooled, file.path(figure_dir, "primary_rate_dlnm_median_curve_source.csv"))
readr::write_csv(rate_curve_pooled, file.path(figure_dir, "sensitivity_rate_dlnm_curve_source.csv"))

curve_label_temps <- data.frame(
  percentile = c("90th percentile", "95th percentile", "99th percentile"),
  tmax_mean_c = c(33.0, 34.0, 36.5),
  stringsAsFactors = FALSE
)
curve_labels <- curve_label_temps |>
  dplyr::left_join(
    rate_curve_pooled |>
      dplyr::select("tmax_mean_c", "rr", "rr_low", "rr_high", "k_sites"),
    by = "tmax_mean_c"
  ) |>
  dplyr::mutate(
    tmax_f = .data$tmax_mean_c * 9 / 5 + 32,
    percentile = factor(.data$percentile, levels = c("90th percentile", "95th percentile", "99th percentile")),
    label_line = sprintf(
      "%s (%.0f °F): RR %.2f (%.2f, %.2f)",
      .data$percentile,
      .data$tmax_f,
      .data$rr,
      .data$rr_low,
      .data$rr_high
    )
  )
readr::write_csv(curve_labels, file.path(figure_dir, "primary_rate_dlnm_median_curve_label_points.csv"))

percentile_colors <- c(
  "90th percentile" = "#E68613",
  "95th percentile" = "#D43F3A",
  "99th percentile" = "#7B3294"
)
curve_label_text <- curve_labels |>
  dplyr::arrange(.data$percentile) |>
  dplyr::mutate(
    annotation_x = -17.2,
    annotation_y = c(3.35, 3.02, 2.72)
  )

site_legend <- data.frame(
  label = c("Fewer OHCA cases", "More OHCA cases"),
  x_start = c(31.0, 31.0),
  x_end = c(34.5, 34.5),
  y = c(0.34, 0.29),
  alpha = c(0.25, 0.82),
  stringsAsFactors = FALSE
)

rate_curve_fig <- ggplot2::ggplot() +
  ggplot2::geom_hline(yintercept = 1, color = "grey35", linewidth = 0.45, linetype = "dashed") +
  ggplot2::geom_vline(
    data = median_reference,
    ggplot2::aes(xintercept = .data$reference_temp_c),
    color = "grey25",
    linewidth = 0.55,
    linetype = "dotted"
  ) +
  ggplot2::geom_line(
    data = rate_curve_site,
    ggplot2::aes(
      x = .data$tmax_mean_c,
      y = .data$rr,
      group = .data$site_name,
      alpha = .data$site_alpha
    ),
    color = "grey67",
    linewidth = 0.75
  ) +
  ggplot2::scale_alpha_identity() +
  ggplot2::geom_ribbon(
    data = rate_curve_pooled,
    ggplot2::aes(x = .data$tmax_mean_c, ymin = .data$rr_low, ymax = .data$rr_high),
    fill = "#0f6b78",
    alpha = 0.18
  ) +
  ggplot2::geom_line(
    data = rate_curve_pooled,
    ggplot2::aes(x = .data$tmax_mean_c, y = .data$rr),
    color = "#0f6b78",
    linewidth = 1.35
  ) +
  ggplot2::geom_point(
    data = curve_labels,
    ggplot2::aes(x = .data$tmax_mean_c, y = .data$rr, color = .data$percentile),
    fill = "white",
    shape = 21,
    stroke = 1.1,
    size = 2.9
  ) +
  ggplot2::geom_text(
    data = curve_label_text,
    ggplot2::aes(x = .data$annotation_x, y = .data$annotation_y, label = .data$label_line, color = .data$percentile),
    hjust = 0,
    size = 3.05,
    fontface = "bold",
    show.legend = FALSE
  ) +
  ggplot2::geom_point(
    data = median_reference,
    ggplot2::aes(x = .data$reference_temp_c, y = 1),
    color = "grey20",
    fill = "white",
    shape = 21,
    stroke = 1.05,
    size = 2.8
  ) +
  ggplot2::geom_label(
    data = median_reference,
    ggplot2::aes(
      x = .data$reference_temp_c,
      y = 0.72,
      label = sprintf("Pooled median\n%.0f °F", .data$reference_temp_f)
    ),
    color = "grey15",
    fill = "white",
    linewidth = 0.25,
    size = 2.9,
    lineheight = 0.95
  ) +
  ggplot2::geom_segment(
    data = site_legend,
    ggplot2::aes(x = .data$x_start, xend = .data$x_end, y = .data$y, yend = .data$y, alpha = .data$alpha),
    color = "grey55",
    linewidth = 1.2,
    lineend = "round"
  ) +
  ggplot2::geom_text(
    data = site_legend,
    ggplot2::aes(x = .data$x_start - 0.4, y = .data$y, label = .data$label),
    hjust = 1,
    color = "grey25",
    size = 2.8
  ) +
  ggplot2::scale_color_manual(values = percentile_colors, guide = "none") +
  ggplot2::scale_x_continuous(
    breaks = x_breaks_c,
    labels = fahrenheit_breaks,
    expand = ggplot2::expansion(mult = c(0.01, 0.02))
  ) +
  ggplot2::scale_y_log10(
    breaks = c(0.25, 0.5, 0.75, 1, 1.5, 2, 3, 4),
    labels = c("0.25", "0.5", "0.75", "1", "1.5", "2", "3", "4")
  ) +
  ggplot2::coord_cartesian(xlim = x_limits_c, ylim = c(0.25, 4)) +
  ggplot2::labs(
    x = "Daily maximum temperature (°F)",
    y = "Cumulative relative rate"
  ) +
  ggplot2::theme_classic(base_size = 12) +
  ggplot2::theme(
    axis.title = ggplot2::element_text(face = "bold"),
    axis.text = ggplot2::element_text(color = "grey15"),
    plot.margin = ggplot2::margin(12, 16, 12, 12)
  )

ggplot2::ggsave(file.path(figure_dir, "primary_rate_dlnm_median_curve.png"), rate_curve_fig, width = 8.2, height = 5.7, dpi = 600)
ggplot2::ggsave(file.path(figure_dir, "primary_rate_dlnm_median_curve.pdf"), rate_curve_fig, width = 8.2, height = 5.7)
ggplot2::ggsave(file.path(figure_dir, "sensitivity_rate_dlnm_curve.png"), rate_curve_fig, width = 8.2, height = 5.7, dpi = 600)
ggplot2::ggsave(file.path(figure_dir, "sensitivity_rate_dlnm_curve.pdf"), rate_curve_fig, width = 8.2, height = 5.7)

overall <- pooled_results |>
  dplyr::filter(
    .data$export_family == "rate_dlnm",
    .data$stratum == "Overall",
    .data$model == "rate_median_humidity_adjusted",
    .data$reference_type == "median"
  )
strata <- pooled_results |>
  dplyr::filter(
    .data$export_family == "rate_dlnm",
    .data$stratum != "Overall",
    .data$model == "rate_stratified_humidity_adjusted",
    .data$reference_type == "median"
  )

forest <- dplyr::bind_rows(overall, strata) |>
  dplyr::mutate(
    analysis_family = "DLNM",
    analysis = .data$export_family,
    contrast = "median-referenced cumulative effect",
    lag_window = "Modeled lag window",
    effect_measure = "RR",
    log_effect = .data$log_rr,
    standard_error = .data$log_rr_se,
    ratio = .data$rr,
    ratio_low = .data$rr_low,
    ratio_high = .data$rr_high,
    ratio_ci = fmt_rr(.data$rr, .data$rr_low, .data$rr_high),
    interpretation_note = "Random-effects pooled DLNM relative rate."
  ) |>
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
    i2_label = fmt_i2(.data$i2),
    group = factor(.data$group, levels = c("Overall", "Sex", "Age", "Race", "Ethnicity"))
  ) |>
  dplyr::arrange(.data$row_order)

forest <- forest |>
  dplyr::mutate(
    section = factor(as.character(.data$group), levels = c("Overall", "Sex", "Age", "Race", "Ethnicity")),
    label = factor(.data$label, levels = unique(.data$label)),
    rr_label_plot = sprintf("%.2f\n(%.2f, %.2f)", .data$ratio, .data$ratio_low, .data$ratio_high),
    label_y = .data$ratio_high * 1.08
  )
readr::write_csv(forest, file.path(figure_dir, "sensitivity_rate_dlnm_stratified_forest_source.csv"))
readr::write_csv(forest, file.path(figure_dir, "primary_rate_dlnm_stratified_forest_source.csv"))

y_min <- min(0.55, min(forest$ratio_low, na.rm = TRUE) * 0.85)
y_max <- max(3, max(forest$label_y, na.rm = TRUE) * 1.2)

rate_forest_fig <- ggplot2::ggplot(forest, ggplot2::aes(x = .data$label, y = .data$ratio)) +
  ggplot2::geom_hline(yintercept = 1, linetype = "dashed", linewidth = 0.5, color = "grey35") +
  ggplot2::geom_linerange(
    ggplot2::aes(ymin = .data$ratio_low, ymax = .data$ratio_high),
    linewidth = 0.85,
    color = "grey20"
  ) +
  ggplot2::geom_point(size = 3.1, color = "grey10") +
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
    breaks = c(0.5, 0.75, 1, 1.5, 2, 3),
    labels = c("0.5", "0.75", "1", "1.5", "2", "3"),
    limits = c(y_min, y_max),
    expand = ggplot2::expansion(mult = c(0.03, 0.12))
  ) +
  ggplot2::labs(
    title = "Stratified rate DLNM associations",
    x = NULL,
    y = "Cumulative relative rate"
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

ggplot2::ggsave(file.path(figure_dir, "primary_rate_dlnm_stratified_forest.png"), rate_forest_fig, width = 8.2, height = 5.1, dpi = 600)
ggplot2::ggsave(file.path(figure_dir, "primary_rate_dlnm_stratified_forest.pdf"), rate_forest_fig, width = 8.2, height = 5.1)
ggplot2::ggsave(file.path(figure_dir, "sensitivity_rate_dlnm_stratified_forest.png"), rate_forest_fig, width = 8.2, height = 5.1, dpi = 600)
ggplot2::ggsave(file.path(figure_dir, "sensitivity_rate_dlnm_stratified_forest.pdf"), rate_forest_fig, width = 8.2, height = 5.1)

rate_lag_specific_site <- read_bind("^[^_]+_rate_lag30_hot_temperature_lag_specific_rr[.]csv$")
rate_cumulative_site <- read_bind("^[^_]+_rate_lag30_hot_temperature_cumulative_rr_by_lag[.]csv$")

if (nrow(rate_lag_specific_site) == 0 || nrow(rate_cumulative_site) == 0) {
  stop("Missing rate lag-30 diagnostic federated exports. Run sites through 04e_rate_lag30_diagnostic_plots.R and 07_export_federated_results.R first.", call. = FALSE)
}

rate_lag_specific <- pool_by(rate_lag_specific_site, c("analysis_period", "lag")) |>
  dplyr::arrange(.data$lag)

rate_lag_windows_all <- pool_by(rate_cumulative_site, c("analysis_period", "lag_start", "lag_end")) |>
  dplyr::arrange(.data$lag_end) |>
  dplyr::mutate(lag_label = paste0("Lag 0-", .data$lag_end))
rate_lag_windows_all$lag_label[rate_lag_windows_all$lag_end == 0] <- "Lag 0"

selected_lag_ends <- c(0, 1, 2, 3, 4, 5, 7, 10, 14, 21, 30)
rate_lag_windows <- rate_lag_windows_all |>
  dplyr::filter(.data$lag_end %in% selected_lag_ends) |>
  dplyr::mutate(
    lag_label = factor(.data$lag_label, levels = rev(.data$lag_label[order(.data$lag_end)])),
    rr_label = sprintf("%.2f (%.2f, %.2f); I\u00b2 = %.0f%%", .data$rr, .data$rr_low, .data$rr_high, .data$i2)
  )

readr::write_csv(rate_lag_specific, file.path(figure_dir, "sensitivity_rate_dlnm_lag_specific_source.csv"))
readr::write_csv(rate_lag_windows_all, file.path(figure_dir, "sensitivity_rate_dlnm_lag_window_all_windows_source.csv"))
readr::write_csv(rate_lag_windows, file.path(figure_dir, "sensitivity_rate_dlnm_lag_window_forest_source.csv"))

lag_a <- ggplot2::ggplot(rate_lag_specific, ggplot2::aes(x = .data$lag, y = .data$rr)) +
  ggplot2::geom_hline(yintercept = 1, linetype = "dashed", color = "grey35", linewidth = 0.45) +
  ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$rr_low, ymax = .data$rr_high), fill = "grey70", alpha = 0.28) +
  ggplot2::geom_line(color = "black", linewidth = 1.15) +
  ggplot2::geom_point(color = "black", size = 2) +
  ggplot2::scale_x_continuous(breaks = seq(0, 30, by = 5), limits = c(0, 30)) +
  ggplot2::scale_y_log10(
    breaks = c(0.96, 0.98, 1, 1.02, 1.04, 1.06, 1.08),
    labels = c("0.96", "0.98", "1.00", "1.02", "1.04", "1.06", "1.08"),
    limits = c(0.95, 1.08)
  ) +
  ggplot2::labs(title = "A. Rate DLNM lag-specific associations through 30 days", x = "Lag since exposure day", y = "Lag-specific relative rate") +
  ggplot2::theme_classic(base_size = 11.5) +
  ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 12.5), axis.title = ggplot2::element_text(face = "bold"))

x_text_lag <- max(rate_lag_windows$rr_high, na.rm = TRUE) * 1.18
x_max_lag <- max(rate_lag_windows$rr_high, na.rm = TRUE) * 2.7
lag_b <- ggplot2::ggplot(rate_lag_windows, ggplot2::aes(x = .data$rr, y = .data$lag_label)) +
  ggplot2::geom_vline(xintercept = 1, linetype = "dashed", color = "grey35", linewidth = 0.45) +
  ggplot2::geom_errorbar(ggplot2::aes(xmin = .data$rr_low, xmax = .data$rr_high), orientation = "y", width = 0.18, color = "black", linewidth = 0.85) +
  ggplot2::geom_point(color = "black", size = 2.8) +
  ggplot2::geom_text(ggplot2::aes(x = x_text_lag, label = .data$rr_label), hjust = 0, size = 3.0, color = "grey12") +
  ggplot2::annotate("text", x = x_text_lag, y = length(selected_lag_ends) + 0.65, label = "RR (95% CI); I\u00b2", hjust = 0, fontface = "bold", size = 3.05) +
  ggplot2::scale_x_log10(breaks = c(0.75, 1, 1.25, 1.5, 2), labels = c("0.75", "1", "1.25", "1.5", "2"), limits = c(0.7, x_max_lag)) +
  ggplot2::labs(title = "B. Rate DLNM cumulative lag-window relative rates", x = "Cumulative relative rate", y = NULL) +
  ggplot2::theme_classic(base_size = 11.5) +
  ggplot2::theme(
    plot.title = ggplot2::element_text(face = "bold", size = 12.5),
    axis.title = ggplot2::element_text(face = "bold"),
    axis.line.y = ggplot2::element_blank(),
    axis.ticks.y = ggplot2::element_blank(),
    plot.margin = ggplot2::margin(8, 36, 8, 8)
  ) +
  ggplot2::coord_cartesian(clip = "off")

rate_lag_fig <- lag_a / lag_b + patchwork::plot_layout(heights = c(0.48, 0.52))
ggplot2::ggsave(file.path(figure_dir, "sensitivity_rate_dlnm_lag_specific_and_window_forest.png"), rate_lag_fig, width = 8.2, height = 8.2, dpi = 600)
ggplot2::ggsave(file.path(figure_dir, "sensitivity_rate_dlnm_lag_specific_and_window_forest.pdf"), rate_lag_fig, width = 8.2, height = 8.2)

message("Wrote rate DLNM sensitivity figures to ", figure_dir)
