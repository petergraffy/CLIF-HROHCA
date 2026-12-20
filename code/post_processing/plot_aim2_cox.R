#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L)
  stop("Usage: Rscript code/post_processing/plot_aim2_cox.R OUTPUT_STEM POOLED_DIR")
stem <- args[1]
pool_dir <- args[2]
outcomes <- c(death = "Hospital death", hospice = "Hospice", home_discharge = "Discharge home")

temperature <- readr::read_csv(file.path(pool_dir, "pooled_estimates.csv"), show_col_types = FALSE) |>
  filter(model == "cause_specific_cox", reference_c == 20, hot_c %in% 30:35) |>
  arrange(hot_c) |>
  mutate(covariate = "Maximum temperature",
         contrast = sprintf("%d °C vs %d °C", hot_c, reference_c))
covariate_path <- file.path(pool_dir, "pooled_cox_covariates.csv")
covariates <- if (file.exists(covariate_path)) readr::read_csv(covariate_path, show_col_types = FALSE)
groups <- c("Maximum temperature", "Age", "Sex", "Race", "Ethnicity", "Charlson score",
            "Maximum relative humidity", "Admission year", "Season")
estimates <- bind_rows(temperature, covariates) |>
  filter(endpoint %in% names(outcomes), k >= 2,
         is.finite(estimate), is.finite(low), is.finite(high), low > 0) |>
  mutate(covariate = factor(covariate, levels = groups),
         outcome = factor(outcomes[endpoint], levels = unname(outcomes))) |>
  arrange(covariate, contrast, outcome)
if (!nrow(estimates)) stop("No pooled Cox estimates for the requested endpoints")

rows <- distinct(estimates, covariate, contrast) |>
  group_by(covariate) |>
  mutate(first = row_number() == 1L) |>
  ungroup() |>
  mutate(position = rev(seq_len(n())) + n_distinct(covariate) - match(covariate, unique(covariate)))
headers <- filter(rows, first) |>
  transmute(position = position + 1, row_label = as.character(covariate))
axis_rows <- bind_rows(transmute(rows, position, row_label = contrast), headers) |>
  arrange(position)
estimates <- left_join(estimates, select(rows, covariate, contrast, position),
                       by = c("covariate", "contrast"), relationship = "many-to-one")
x_limits <- 2^c(floor(log2(min(.25, estimates$estimate))),
                ceiling(log2(max(4, estimates$estimate))))
exponents <- seq(log2(x_limits[1]), log2(x_limits[2]))
x_ticks <- 2^sort(unique(c(0, exponents[seq(1, length(exponents), by = ceiling(length(exponents) / 7))])))
estimates <- mutate(estimates, left = pmax(low, x_limits[1]), right = pmin(high, x_limits[2]))
left_arrows <- filter(estimates, low < left)
right_arrows <- filter(estimates, high > right)
has_arrows <- nrow(left_arrows) + nrow(right_arrows) > 0L
arrowhead <- grid::arrow(length = grid::unit(5, "pt"), type = "closed")
figure <- ggplot(estimates, aes(estimate, position)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "#637684", linewidth = .45) +
  geom_segment(aes(x = left, xend = right, yend = position), color = "#2D5067", linewidth = .6) +
  geom_segment(data = left_arrows, aes(x = pmin(right, left * 1.2), xend = left, yend = position),
               color = "#2D5067", linewidth = .6, arrow = arrowhead) +
  geom_segment(data = right_arrows, aes(x = pmax(left, right / 1.2), xend = right, yend = position),
               color = "#2D5067", linewidth = .6, arrow = arrowhead) +
  geom_point(color = "#2D5067", size = 2.4) +
  facet_grid(cols = vars(outcome), drop = FALSE) +
  scale_x_log10(breaks = x_ticks, labels = scales::label_number(drop0trailing = TRUE)) +
  scale_y_continuous(breaks = axis_rows$position, labels = axis_rows$row_label,
                     limits = c(0.55, max(axis_rows$position) + .5), expand = expansion(add = 0)) +
  labs(x = "Pooled cause-specific hazard ratio (95% CI)", y = NULL,
       caption = if (has_arrows) "Arrows indicate confidence intervals that extend beyond the axis.") +
  theme_minimal(base_size = 11) +
  theme(panel.grid = element_blank(),
        panel.border = element_rect(fill = NA, color = "#637684", linewidth = .4),
        strip.text = element_text(face = "bold"),
        axis.text.y = element_text(color = "#253644"),
        panel.spacing.x = grid::unit(8, "pt"))

dir.create(dirname(stem), recursive = TRUE, showWarnings = FALSE)
readr::write_csv(select(estimates, endpoint, covariate, contrast, estimate, low, high, k, n,
                        any_of("k_ridge")),
                 paste0(stem, "_source.csv"))
height <- max(4.5, 1.5 + 0.29 * nrow(axis_rows))
ggsave(paste0(stem, ".pdf"), figure, width = 9.2, height = height, bg = "white")
ggsave(paste0(stem, ".png"), figure, width = 9.2, height = height, dpi = 300, bg = "white")
