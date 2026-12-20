#!/usr/bin/env Rscript
# Pooled OHCA count contrasts from the primary distributed lag model.
suppressPackageStartupMessages(library(ggplot2))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) {
  stop("Usage: Rscript code/post_processing/plot_aim1_reference_heatmap.R CONTRASTS_CSV OUTPUT_STEM")
}
stem <- args[2L]
d <- read.csv(args[1L])
if (all(c("lag_min", "lag_max") %in% names(d))) {
  d <- subset(d, lag_min == 0 & lag_max == 5)
}
d <- subset(d, model == "ohca_count" & hot_c %in% 30:35 & reference_c %in% 15:25)
d <- d[order(d$hot_c, d$reference_c), ]
stopifnot(nrow(d) == 66L, !anyDuplicated(d[c("hot_c", "reference_c")]),
          all(d$k >= 2), all(lengths(strsplit(d$sites, "+", fixed = TRUE)) == d$k),
          all(is.finite(d$high) & d$low > 0 & d$low <= d$rr & d$rr <= d$high))
d$ci_excludes_one <- d$low > 1 | d$high < 1
dir.create(dirname(stem), recursive = TRUE, showWarnings = FALSE)
write.csv(d, paste0(stem, ".csv"), row.names = FALSE)

# Select text colour using the luminance of each cell's background.
palette <- c("#FFF6DF", "#FAD598", "#F19B60", "#D55C39", "#A32A2B", "#691631")
limits <- c(floor(min(d$rr) * 20), ceiling(max(d$rr) * 20)) / 20
fill <- scales::col_numeric(palette, limits)(d$rr)
rgb <- col2rgb(fill) / 255
linear <- ifelse(rgb <= .04045, rgb / 12.92, ((rgb + .055) / 1.055)^2.4)
lum <- drop(c(.2126, .7152, .0722) %*% linear)
d$ink <- ifelse(lum < .185, "white", "#130F0B")

p <- ggplot(d, aes(reference_c, hot_c)) +
  geom_tile(aes(fill = rr), colour = "white", linewidth = .45) +
  geom_text(aes(label = sprintf("%.2f", rr), colour = ink), size = 3.45) +
  geom_text(data = subset(d, ci_excludes_one), aes(colour = ink), label = "*",
            nudge_x = .28, nudge_y = .045, size = 3.45, fontface = "bold") +
  scale_colour_identity() +
  scale_fill_gradientn(colours = palette, limits = limits,
                       breaks = seq(limits[1], limits[2], by = .05),
                       labels = scales::label_number(accuracy = .01),
                       guide = guide_colourbar(barwidth = grid::unit(65, "mm"),
                                               barheight = grid::unit(3, "mm"))) +
  scale_x_continuous(breaks = 15:25, expand = c(0, 0)) +
  scale_y_reverse(breaks = 30:35, expand = c(0, 0)) +
  labs(x = "Reference temperature (°C)", y = "Daily maximum temperature (°C)",
       fill = "OHCA admission count ratio, lags 0–5 days",
       caption = "* Pointwise 95% CI excludes 1.00.") +
  theme_classic(base_size = 11) +
  theme(axis.line = element_blank(), axis.ticks = element_blank(),
        axis.text = element_text(colour = "grey10", size = 10),
        axis.title.x = element_text(margin = margin(t = 6)),
        axis.title.y = element_text(margin = margin(r = 7)),
        legend.position = "top", legend.title = element_text(size = 10, margin = margin(r = 20)),
        legend.margin = margin(0, 0, 3, 0), legend.box.spacing = grid::unit(6, "pt"),
        plot.caption = element_text(hjust = 0, size = 9, margin = margin(t = 9)),
        plot.margin = margin(8, 12, 8, 10))
ggsave(paste0(stem, ".pdf"), p, device = cairo_pdf, width = 7.4, height = 4.45, bg = "white")
ggsave(paste0(stem, ".png"), p, device = ragg::agg_png, width = 7.4, height = 4.45,
       dpi = 300, bg = "white")
