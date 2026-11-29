#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Usage: Rscript code/post_processing/plot_aim1_figure1.R MODEL_DIR OUTPUT_STEM")
read_model <- function(file) readr::read_csv(file.path(args[1L], file), show_col_types = FALSE)
site <- read_model("site_curves.csv")
pooled <- filter(read_model("pooled_curve.csv"), set == "county_linked")
dist <- read_model("temperature_distributions.csv")
stopifnot(nrow(site) > 0, nrow(pooled) > 0,
          all(is.finite(dist$temp_c) & dist$observations > 0))
has_densities <- all(c("county_days", "ohca_admissions") %in% dist$population)
reference <- unique(pooled$reference_c)
stopifnot(length(reference) == 1L)

site_labels <- c(NU = "Northwestern", RUMC = "Rush")
label_site <- function(x) coalesce(unname(site_labels[x]), x)
series <- c("Pooled", sort(unique(label_site(c(site$site, dist$site)))))
site <- mutate(site, series = label_site(site))
dist <- mutate(dist, series = label_site(site))
curves <- bind_rows(site, mutate(pooled, series = "Pooled"))
pilot_colors <- c(Pooled = "#172B3A", UCMC = "#674399", Northwestern = "#007B80", Rush = "#A45A00")
new_sites <- setdiff(series, names(pilot_colors))
colors <- c(pilot_colors, setNames(scales::hue_pal()(length(series))[seq_along(new_sites)], new_sites))
weights <- setNames(ifelse(series == "Pooled", 1.1, 0.62), series)

# Use the same bandwidth and temperature range so the two densities are comparable.
bandwidth <- 1.5
extent <- if (has_densities) range(dist$temp_c, curves$temp_c) else range(curves$temp_c)
bounds <- extent + c(-1, 1) * (3 * bandwidth)
densities <- tibble(population = character(), series = character(), temp_c = numeric(),
                    density = numeric(), n = numeric())
if (has_densities) {
  densities <- bind_rows(dist, mutate(dist, series = "Pooled")) |>
    group_by(population, series) |>
    group_modify(function(data, key) {
      by_temp <- summarise(group_by(data, temp_c), observations = sum(observations), .groups = "drop")
      estimate <- density(by_temp$temp_c, weights = by_temp$observations / sum(by_temp$observations),
                          bw = bandwidth, from = bounds[1], to = bounds[2], n = 512)
      tibble(temp_c = estimate$x, density = estimate$y, n = sum(by_temp$observations))
    }) |>
    ungroup()
}
counts <- distinct(densities, population, series, n)
density_n <- function(pop) {
  n <- filter(counts, series == "Pooled", population == pop)$n
  scales::comma(n)
}

temp_axis <- scale_x_continuous(breaks = scales::breaks_width(10), limits = bounds, expand = expansion(mult = 0))
series_scale <- scale_color_manual(values = colors, breaks = series)
series_linewidth <- scale_linewidth_manual(values = weights, guide = "none")
ref_line <- geom_vline(xintercept = reference, color = "#798A97", linewidth = 0.35, linetype = "dotted")
base <- theme_minimal(base_size = 11) +
  theme(plot.title = element_text(face = "bold", color = "#172B3A", size = 12),
        plot.subtitle = element_text(color = "#465762", size = 10),
        axis.title = element_text(color = "#172B3A", face = "bold"),
        axis.text = element_text(color = "#465762"),
        panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank(),
        panel.grid.major.y = element_line(color = "#E0E7EB", linewidth = 0.35),
        legend.position = "top", legend.justification = "left", legend.title = element_blank(),
        plot.margin = margin(6, 14, 5, 12))

curve <- ggplot(curves, aes(temp_c, rr, color = series)) +
  geom_ribbon(data = pooled, aes(temp_c, ymin = low, ymax = high), inherit.aes = FALSE,
              fill = "#A6BECF", alpha = 0.42) +
  geom_hline(yintercept = 1, color = "#798A97", linewidth = 0.4, linetype = "dashed") +
  ref_line +
  geom_line(aes(linewidth = series), lineend = "round") +
  series_scale + series_linewidth + temp_axis +
  scale_y_log10(breaks = c(0.125, 0.25, 0.5, 1, 2, 4, 8), labels = scales::label_number()) +
  labs(title = "A  ·  OHCA admission counts", y = "Admission count ratio", x = NULL) +
  base + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())

density_panel <- function(pop, title, x = NULL) {
  data <- filter(densities, population == pop)
  ggplot(data, aes(temp_c, density, color = series)) +
    geom_area(data = filter(data, series == "Pooled"), fill = "#A6BECF", alpha = 0.26,
              color = NA, show.legend = FALSE) +
    ref_line +
    geom_line(aes(linewidth = series), lineend = "round") +
    series_scale + series_linewidth + temp_axis +
    labs(title = title, x = x, y = "Density") +
    base + theme(legend.position = "none")
}
caption <- "Shading shows pointwise 95% confidence intervals for the pooled curve."
if (has_densities) {
  days <- density_panel("county_days", paste0("B  ·  Fitted site-county-days (", density_n("county_days"), ")")) +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
  admissions <- density_panel("ohca_admissions",
                              paste0("C  ·  OHCA admissions (", density_n("ohca_admissions"), ")"),
                              x = "Daily maximum hospital-county temperature (°C)")
  figure <- (curve / days / admissions) + plot_layout(heights = c(1.65, 1, 1))
  caption <- c("Shading in A shows pointwise 95% confidence intervals for the pooled curve.",
               "B weights each fitted site-county-day equally. C weights by the number of OHCA admissions on each day.",
               "C uses admission-day maximum temperature. Densities use a 1.5 °C bandwidth.")
  if (!all(site$site %in% dist$site)) {
    density_sites <- densities |>
      filter(series != "Pooled") |>
      group_by(population) |>
      summarise(sites = paste(sort(unique(series)), collapse = ", "), .groups = "drop")
    caption <- c(caption, paste0("Density sites in B: ", density_sites$sites[density_sites$population == "county_days"],
                                  ". In C: ", density_sites$sites[density_sites$population == "ohca_admissions"], "."))
  }
} else {
  figure <- wrap_plots(curve + labs(title = "OHCA admission counts",
                                     x = "Daily maximum hospital-county temperature (°C)") +
    theme(axis.text.x = element_text(), axis.ticks.x = element_line()))
}
figure <- figure +
  plot_annotation(
    title = "Temperature and OHCA ICU admissions",
    subtitle = paste0("Cumulative DLNM association over lags 0–5 · Reference ", reference, " °C"),
    caption = paste(caption, collapse = "\n"),
    theme = theme(plot.title = element_text(size = 20, face = "bold", color = "#172B3A"),
                  plot.subtitle = element_text(size = 11, color = "#465762", margin = margin(b = 7)),
                  plot.caption = element_text(hjust = 0, size = 9, color = "#465762")))

dir.create(dirname(args[2L]), recursive = TRUE, showWarnings = FALSE)
write.csv(densities, paste0(args[2L], "_densities.csv"), row.names = FALSE)
height <- if (has_densities) 8.5 else 4.5
ggsave(paste0(args[2L], ".png"), figure, width = 9.0, height = height, dpi = 220, bg = "white")
ggsave(paste0(args[2L], ".pdf"), figure, width = 9.0, height = height, bg = "white", device = cairo_pdf)
