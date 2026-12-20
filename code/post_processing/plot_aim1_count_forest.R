#!/usr/bin/env Rscript
# Use the pooled scalar contrasts, not values read from the pooled spline curve.
library(grid)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) {
  stop("Usage: Rscript code/post_processing/plot_aim1_count_forest.R CONTRASTS_CSV OUTPUT_STEM")
}
stem <- args[2L]
d <- read.csv(args[1L])
if (all(c("lag_min", "lag_max") %in% names(d))) {
  d <- subset(d, lag_min == 0 & lag_max == 5)
}
d <- subset(d, model == "ohca_count" & reference_c == 20 & hot_c %in% 30:35)
d <- d[order(d$hot_c), ]
stopifnot(nrow(d) == 6L, all(d$hot_c == 30:35), all(d$k >= 2),
          all(lengths(strsplit(d$sites, "+", fixed = TRUE)) == d$k),
          all(is.finite(d$high) & d$low > 0 & d$low <= d$rr & d$rr <= d$high))
dir.create(dirname(stem), recursive = TRUE, showWarnings = FALSE)
write.csv(d, paste0(stem, ".csv"), row.names = FALSE)

draw_forest <- function() {
  grid.newpage()
  ink <- "#181818"
  text_at <- function(x, y, label, size = 10, bold = FALSE, color = ink) {
    grid.text(label, x, y, gp = gpar(col = color, fontsize = size,
              fontface = if (bold) "bold" else "plain", fontfamily = "sans"))
  }
  segment <- function(x1, y1, x2, y2, color, width, style = "solid") {
    grid.segments(x1, y1, x2, y2, gp = gpar(col = color, lwd = width,
                  lty = style, lineend = "butt"))
  }
  ticks <- seq(.8, 1.8, by = .2)
  limits <- range(ticks, d$low * .965, d$high * 1.035)
  if (limits[1] < min(ticks) || limits[2] > 1.8) {
    ticks <- sort(unique(c(1, scales::breaks_log(n = 6)(limits))))
    ticks <- ticks[ticks >= limits[1] & ticks <= limits[2]]
  }
  left <- .197
  right <- .724
  xpos <- function(ratio) left + (right - left) * log(ratio / limits[1]) / diff(log(limits))
  y <- seq(.80, .265, length.out = nrow(d))
  text_at(c(.096, .86), .933, c("Temperature", "Count ratio (95% CI)"), 10, TRUE)
  segment(.016, .871, .984, .871, ink, .75)
  segment(xpos(1), .871, xpos(1), .19, "grey50", .9, "dashed")
  text_at(.096, y, sprintf("%d°C vs 20°C", d$hot_c))
  text_at(.86, y, sprintf("%.2f (%.2f–%.2f)", d$rr, d$low, d$high))
  segment(xpos(d$low), y, xpos(d$high), y, ink, 1.2)
  grid.rect(xpos(d$rr), y, width = unit(2.2, "mm"), height = unit(2.2, "mm"),
            gp = gpar(col = NA, fill = ink))
  segment(left, .19, right, .19, ink, .85)
  segment(xpos(ticks), .19, xpos(ticks), .169, ink, .85)
  text_at(xpos(ticks), .126, sprintf("%.1f", ticks), 9)
  text_at((left + right) / 2, .048, "OHCA admission count ratio, lags 0–5 days", 10)
}

cairo_pdf(paste0(stem, ".pdf"), width = 7.2, height = 3.1, bg = "white")
draw_forest()
invisible(dev.off())
ragg::agg_png(paste0(stem, ".png"), width = 7.2, height = 3.1, units = "in",
              res = 300, background = "white")
draw_forest()
invisible(dev.off())
