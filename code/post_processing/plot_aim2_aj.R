#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L)
  stop("Usage: Rscript code/post_processing/plot_aim2_aj.R OUTPUT_STEM SITE_DIR ...")
stem <- args[[1L]]
site_dirs <- args[-1L]
endpoints <- c(death = "Hospital death", hospice = "Hospice", home_discharge = "Discharged home")
temperatures <- c(20, 30:34)
days <- c(0, 7, 14, 21, 28)

read_site <- function(file) {
  bind_rows(lapply(file.path(site_dirs, file), readr::read_csv, show_col_types = FALSE))
}
pool_aj <- function(data, keys) {
  data |>
    group_by(across(all_of(keys))) |>
    summarise(probability = weighted.mean(probability, n),
              se = if (all(is.finite(se))) sqrt(sum((n / sum(n) * se)^2)) else NA_real_,
              n = sum(n), at_risk = sum(at_risk), n_sites = n_distinct(site),
              sites = paste(sort(site), collapse = "+"), .groups = "drop") |>
    mutate(low = pmax(0, probability - qnorm(.975) * se),
           high = pmin(1, probability + qnorm(.975) * se))
}
by_threshold <- read_site("aalen_johansen_temperature_threshold.csv")
if (!nrow(by_threshold)) stop("No observed temperature thresholds were returned.")
stopifnot(!anyDuplicated(select(by_threshold, site, threshold_c, endpoint, day)))
supported <- filter(by_threshold, n >= 10, threshold_c %in% temperatures)
if (!nrow(supported)) stop("No site has at least 10 patients at or above a requested temperature threshold.")
primary <- read_site("aalen_johansen.csv")
stopifnot(!anyDuplicated(select(primary, site, endpoint, day)))
curves <- pool_aj(supported, c("threshold_c", "endpoint", "day"))
risk <- distinct(curves, threshold_c, day, n, at_risk, n_sites, sites)
membership <- by_threshold |>
  filter(threshold_c %in% temperatures) |>
  distinct(site, threshold_c, n) |>
  mutate(included = n >= 10)
dir.create(dirname(stem), recursive = TRUE, showWarnings = FALSE)
readr::write_csv(curves, paste0(stem, ".csv"))
readr::write_csv(pool_aj(primary, c("endpoint", "day")), paste0(stem, "_overall.csv"))
readr::write_csv(risk, paste0(stem, "_risk_table.csv"))
readr::write_csv(membership, paste0(stem, "_site_contributions.csv"))

labels <- paste0(temperatures, " °C+")
colors <- setNames(c("#253644", "#147F89", "#46876C", "#8A8240", "#AC7139", "#B75544"), labels)
types <- setNames(c("dashed", rep("solid", length(labels) - 1L)), labels)
curves <- curves |>
  filter(endpoint %in% names(endpoints)) |>
  mutate(outcome = factor(endpoints[endpoint], levels = unname(endpoints)),
         temperature = factor(paste0(threshold_c, " °C+"), levels = labels))
present <- sort(unique(curves$threshold_c))
x_scale <- scale_x_continuous(breaks = days, expand = expansion(add = c(0.8, 0.8)))
# Hold each daily AJ estimate until the next reported day.
figure <- ggplot(curves, aes(day, probability, color = temperature, linetype = temperature)) +
  geom_step(direction = "hv", linewidth = 0.7) +
  facet_grid(rows = vars(outcome), scales = "free_y", switch = "y") +
  scale_color_manual(values = colors) +
  scale_linetype_manual(values = types) +
  scale_y_continuous(labels = scales::label_percent(accuracy = 1), expand = expansion(mult = c(0, 0.08))) +
  x_scale +
  labs(x = "Days since first ICU admission", y = "Cumulative incidence", color = NULL, linetype = NULL) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "none",
        strip.text.y.left = element_text(angle = 90, face = "bold"),
        strip.placement = "outside", panel.grid = element_blank(),
        panel.border = element_rect(fill = NA, color = "#465762", linewidth = .45),
        axis.ticks.x.bottom = element_line(color = "#465762", linewidth = .35),
        panel.spacing = grid::unit(1, "lines"))

number_row <- filter(risk, day %in% days) |>
  mutate(temperature = factor(paste0(threshold_c, " °C+"), levels = rev(labels)))
risk_plot <- ggplot(number_row, aes(day, temperature, color = temperature, label = scales::comma(at_risk))) +
  geom_segment(data = distinct(number_row, temperature), inherit.aes = FALSE,
               aes(y = temperature, yend = temperature, color = temperature, linetype = temperature),
               x = -2.15, xend = -1.15, linewidth = .65, show.legend = FALSE) +
  geom_text(size = 3.2, show.legend = FALSE) +
  scale_color_manual(values = colors) +
  scale_linetype_manual(values = types) +
  x_scale +
  coord_cartesian(xlim = range(days), clip = "off") +
  labs(x = NULL, y = "Observed at risk") +
  theme_minimal(base_size = 11) +
  theme(panel.grid = element_blank(), axis.text.x = element_blank(),
        axis.title.y = element_text(face = "bold"))
figure <- (figure / risk_plot) +
  plot_layout(heights = c(1, max(0.20, length(present) * 0.042)))
ggsave(paste0(stem, ".png"), figure, width = 8.8, height = 8.7, dpi = 220, bg = "white")
ggsave(paste0(stem, ".pdf"), figure, width = 8.8, height = 8.7, bg = "white")
