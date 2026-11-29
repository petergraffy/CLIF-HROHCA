#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L) stop("Usage: Rscript code/post_processing/plot_aim2_cif.R OUTPUT_STEM SITE_DIR ...")
temperatures <- c(20, 30:35)
endpoints <- c(death = "Hospital death", hospice = "Hospice",
               home_discharge = "Discharged home")

site_curves <- bind_rows(lapply(args[-1L], function(site_dir) {
  readr::read_csv(file.path(site_dir, "standardized_cif.csv"), show_col_types = FALSE)
}))
if ("live_discharge" %in% site_curves$endpoint)
  stop("Rerun the site exporter to obtain separate home and other live discharge curves.")
if (!any(site_curves$endpoint %in% names(endpoints))) stop("No estimable site cumulative incidence curves.")
site_curves <- filter(site_curves, temperature_c %in% temperatures, endpoint %in% names(endpoints))
stopifnot(!anyDuplicated(select(site_curves, site, temperature_c, endpoint, day)))

read_uncertainty <- function(file) {
  paths <- file.path(args[-1L], file)
  bind_rows(lapply(paths[file.exists(paths)], readr::read_csv, show_col_types = FALSE))
}
curve_se <- read_uncertainty("cif_bootstrap_se.csv")
if (nrow(curve_se)) {
  site_curves <- left_join(site_curves, curve_se, by = c("site", "temperature_c", "endpoint", "day"),
                           relationship = "one-to-one")
} else site_curves$bootstrap_se <- NA_real_
pooled_se <- function(n, se) if (all(is.finite(se))) sqrt(sum((n / sum(n) * se)^2)) else NA_real_

site_names <- c(UCMC = "UCMC", NU = "Northwestern", RUMC = "Rush")
supported_curves <- filter(site_curves, in_exposure_range, support_within_1c >= 10)
if (!any(supported_curves$temperature_c == 20) || !any(supported_curves$temperature_c != 20))
  stop("The site returns must support 20°C and at least one hot temperature.")
stopifnot(all(count(supported_curves, site, temperature_c)$n == length(endpoints) * 29L))
curves <- supported_curves |>
  group_by(temperature_c, endpoint, day) |>
  summarise(probability = weighted.mean(probability, n), se = pooled_se(n, bootstrap_se), n = sum(n),
            n_sites = n_distinct(site), sites = paste(sort(site), collapse = "+"), .groups = "drop") |>
  mutate(low = pmax(0, probability - qnorm(.975) * se),
         high = pmin(1, probability + qnorm(.975) * se))
write.csv(curves, paste0(args[[1L]], ".csv"), row.names = FALSE)
membership <- supported_curves |>
  distinct(temperature_c, site, n, support_within_1c) |>
  arrange(temperature_c, site)
write.csv(membership, paste0(args[[1L]], "_site_contributions.csv"), row.names = FALSE)

observed_risk <- bind_rows(lapply(args[-1L], function(site_dir) {
  readr::read_csv(file.path(site_dir, "aalen_johansen.csv"), show_col_types = FALSE) |>
    distinct(site, day, at_risk)
}))
stopifnot(!anyDuplicated(select(observed_risk, site, day)))
risk <- observed_risk |>
  group_by(day) |>
  summarise(at_risk = sum(at_risk), sites = paste(sort(site), collapse = "+"), .groups = "drop")
write.csv(risk, paste0(args[[1L]], "_risk_table.csv"), row.names = FALSE)

# Use the same sites and weights at both temperatures for numerical contrasts,
# even when the displayed reference curve includes more sites.
day28 <- filter(supported_curves, day == 28)
reference <- filter(day28, temperature_c == 20) |>
  select(site, endpoint, reference_probability = probability)
paired <- filter(day28, temperature_c != 20) |>
  inner_join(reference, by = c("site", "endpoint"), relationship = "many-to-one") |>
  rename(hot_c = temperature_c, hot_probability = probability)
site_differences <- read_uncertainty("day28_risk_difference_se.csv")
if (nrow(site_differences)) {
  paired <- left_join(paired, select(site_differences, site, endpoint, hot_c, difference_se = bootstrap_se),
                      by = c("site", "endpoint", "hot_c"), relationship = "one-to-one")
} else paired$difference_se <- rep(NA_real_, nrow(paired))
differences <- paired |>
  group_by(endpoint, hot_c) |>
  summarise(reference_probability = weighted.mean(reference_probability, n),
            hot_probability = weighted.mean(hot_probability, n),
            se_pp = 100 * pooled_se(n, difference_se), n = sum(n), n_sites = n_distinct(site),
            sites = paste(sort(site), collapse = "+"), .groups = "drop") |>
  mutate(reference_c = 20, difference_pp = 100 * (hot_probability - reference_probability),
         low_pp = pmax(-100, difference_pp - qnorm(.975) * se_pp),
         high_pp = pmin(100, difference_pp + qnorm(.975) * se_pp))
write.csv(differences, paste0(args[[1L]], "_day28_risk_differences.csv"), row.names = FALSE)
legend_sites <- distinct(curves, temperature_c, n_sites, sites) |>
  arrange(temperature_c) |>
  mutate(label = paste0(temperature_c, " °C (", n_sites, if_else(n_sites == 1L, " site)", " sites)")))
site_note <- legend_sites |>
  group_by(sites) |>
  summarise(temperature = paste(temperature_c, collapse = ", "), .groups = "drop") |>
  mutate(names = vapply(strsplit(sites, "+", fixed = TRUE), function(ids)
    paste(ifelse(ids %in% names(site_names), unname(site_names[ids]), ids), collapse = ", "), character(1))) |>
  transmute(text = paste0(temperature, " °C (", names, ")")) |>
  pull(text)
temperature_labels <- paste0(temperatures, " °C")
curves <- curves |>
  mutate(event = factor(endpoints[endpoint], levels = unname(endpoints)),
         temperature = factor(paste0(temperature_c, " °C"), levels = temperature_labels))

colors <- setNames(c("#253644", "#147F89", "#46876C", "#8A8240", "#AC7139", "#B75544", "#922B53"),
                   temperature_labels)
types <- setNames(c("dashed", rep("solid", length(temperatures) - 1L)), temperature_labels)
widths <- setNames(c(0.9, rep(0.65, length(temperatures) - 2L), 1.0), temperature_labels)

bands <- filter(curves, temperature_c %in% c(20, 30), is.finite(low), is.finite(high))
band_layers <- if (nrow(bands)) list(
  geom_ribbon(data = bands, aes(day, ymin = low, ymax = high, fill = temperature),
              inherit.aes = FALSE, alpha = 0.14, show.legend = FALSE),
  scale_fill_manual(values = colors)
)
figure <- ggplot(curves, aes(day, probability, color = temperature,
                            linetype = temperature, linewidth = temperature)) +
  band_layers +
  geom_line(lineend = "round") +
  facet_grid(rows = vars(event), scales = "free_y", switch = "y") +
  scale_color_manual(values = colors, breaks = paste0(legend_sites$temperature_c, " °C"),
                     labels = legend_sites$label) +
  scale_linetype_manual(values = types, breaks = paste0(legend_sites$temperature_c, " °C"),
                        labels = legend_sites$label) +
  scale_linewidth_manual(values = widths, guide = "none") +
  guides(color = guide_legend(nrow = 2, byrow = TRUE), linetype = guide_legend(nrow = 2, byrow = TRUE)) +
  scale_x_continuous(breaks = c(0, 7, 14, 21, 28), expand = expansion(add = c(0, 0.5))) +
  scale_y_continuous(labels = scales::label_percent(accuracy = 1),
                     expand = expansion(mult = c(0, 0.08))) +
  labs(
    title = "28-day hospital outcomes",
    subtitle = "Adjusted cumulative incidence from cause-specific Cox models",
    x = NULL, y = "Adjusted cumulative incidence",
    color = "Preceding-day Tmax", linetype = "Preceding-day Tmax"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", color = "#172B3A", size = 22, margin = margin(b = 7)),
    plot.subtitle = element_text(color = "#465762", margin = margin(b = 12)),
    plot.caption = element_text(color = "#465762", hjust = 0, lineheight = 1.15, margin = margin(t = 12)),
    plot.margin = margin(16, 21, 14, 16),
    axis.title = element_text(face = "bold", color = "#172B3A"),
    axis.text = element_text(color = "#465762", size = 10),
    axis.text.x = element_blank(),
    strip.text = element_text(face = "bold", color = "#172B3A", size = 13),
    strip.text.y.left = element_text(angle = 90),
    strip.placement = "outside",
    panel.spacing = grid::unit(1.5, "lines"),
    legend.position = "top",
    legend.justification = "left",
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "#DFE7EC", linewidth = 0.4)
  )

axis_days <- c(0, 7, 14, 21, 28)
risk_panel <- risk |>
  filter(day %in% axis_days) |>
  ggplot(aes(day, 1, label = scales::label_comma()(at_risk))) +
  geom_text(color = "#172B3A", size = 3.4) +
  scale_x_continuous(breaks = axis_days, expand = expansion(add = c(0, 0.5))) +
  coord_cartesian(ylim = c(0.7, 1.3), clip = "off") +
  labs(x = "Days since first ICU admission", y = "Observed\nat risk") +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid = element_blank(), strip.text = element_blank(),
    panel.spacing = grid::unit(1.5, "lines"), axis.text.y = element_blank(),
    axis.text.x = element_text(color = "#465762", size = 10),
    axis.title = element_text(face = "bold", color = "#172B3A"),
    axis.title.y = element_text(angle = 0, hjust = 1, vjust = 0.5),
    plot.margin = margin(3, 21, 3, 16)
  )
figure <- (figure / risk_panel) +
  plot_layout(heights = c(1, 0.13)) +
  plot_annotation(
    caption = paste(if (n_distinct(membership$site) <= 5L)
                      paste("Site contributions by temperature.", paste(site_note, collapse = " | "))
                    else "The accompanying table lists the contributing sites for each temperature.",
                    "Curves use cohort-size weights. The risk counts cover the full observed analysis cohort.",
                    if (nrow(bands)) "Shading shows pointwise 95% intervals at 20 and 30 °C where available."
                    else "Adjusted curve intervals are unavailable for these site returns.",
                    sep = "\n"),
    theme = theme(plot.caption = element_text(hjust = 0, color = "#465762", margin = margin(l = 16, b = 10)))
  )

ggsave(paste0(args[[1L]], ".png"), figure, width = 8.8, height = 8.7, dpi = 220, bg = "white")
ggsave(paste0(args[[1L]], ".pdf"), figure, width = 8.8, height = 8.7, bg = "white")
