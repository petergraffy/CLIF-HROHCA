#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(ggplot2))

args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% 2:3 || (length(args) == 3L && !args[3L] %in% c("--densities", "--full-densities"))) {
  stop("Usage: Rscript code/post_processing/plot_aim1_pooled_curve.R MODEL_DIR OUTPUT_STEM [--densities|--full-densities]")
}
stem <- args[2L]
curve <- subset(read.csv(file.path(args[1L], "pooled_curve.csv")), set == "county_linked")
reference <- unique(curve$reference_c)
stopifnot(nrow(curve) > 0L, length(reference) == 1L, !anyDuplicated(curve$temp_c),
          all(is.finite(curve$rr) & is.finite(curve$low) & is.finite(curve$high) & curve$low > 0))

# Evaluate the existing pooled spline across the union of observed site ranges.
# Keep the contributing sites fixed, and verify against the published common grid.
extend_curve <- function(model_dir, curve, site_curves) {
  sites <- unique(curve$sites)
  stopifnot(length(sites) == 1L)
  ids <- strsplit(sites, "+", fixed = TRUE)[[1L]]
  grid <- sort(unique(site_curves$temp_c[site_curves$site %in% ids]))
  load_count <- function(name) {
    d <- read.csv(file.path(model_dir, name))
    d <- d[d$model == "ohca_count" & d$site %in% ids, ]
    stopifnot(setequal(unique(d$site), ids))
    d
  }
  b <- load_count("reduced_coefficients.csv")
  v <- load_count("reduced_covariances.csv")
  b <- b[order(match(b$site, ids), b$term), ]
  b$component <- factor(b$term)
  blocks <- lapply(ids, function(id) {
    z <- v[v$site == id, ]
    mat <- as.matrix(xtabs(Freq ~ Var1 + Var2, z))
    stopifnot(nrow(z) == 16L, identical(rownames(mat), paste0("b", 1:4)),
              isTRUE(all.equal(unname(mat), unname(t(mat)), check.attributes = FALSE)))
    matrix(as.numeric(mat), 4L, 4L)
  })
  V <- as.matrix(Matrix::bdiag(blocks))
  fit <- metafor::rma.mv(coefficient, V, mods = ~ component - 1, random = ~ component | site,
                         struct = "ID", data = b, method = "REML")
  basis <- splines::ns(grid, knots = c(0, 15, 25), Boundary.knots = c(-40, 45))
  ref <- unique(curve$reference_c)
  contrast <- sweep(basis, 2, predict(basis, ref)[1, ], "-")
  log_rr <- drop(contrast %*% coef(fit))
  se <- sqrt(rowSums((contrast %*% vcov(fit)) * contrast))
  out <- data.frame(set = "county_linked", sites = sites, temp_c = grid, reference_c = ref,
                    rr = exp(log_rr), low = exp(log_rr - 1.96 * se), high = exp(log_rr + 1.96 * se),
                    tau2 = fit$tau2)
  original <- match(curve$temp_c, grid)
  estimates <- c("rr", "low", "high")
  delta <- max(abs(out[original, estimates] - curve[estimates]))
  if (!is.finite(delta) || delta > 1e-6) stop("Extended curve does not reproduce the pooled curve.")
  message("Maximum absolute difference on original grid: ", signif(delta, 3))
  out[original, ] <- curve[names(out)]
  out$in_original_grid <- grid %in% curve$temp_c
  out
}

full <- length(args) == 3L && args[3L] == "--full-densities"
if (full) {
  curve <- extend_curve(args[1L], curve, read.csv(file.path(args[1L], "site_curves.csv")))
}
temp_label <- "Daily maximum temperature in hospital county (°C)"
rr_ticks <- if (full) c(.20, .35, .50, .75, 1, 1.50, 2, 2.50) else c(.70, .80, .90, 1, 1.10, 1.25, 1.50, 2)
figure <- ggplot(curve, aes(temp_c, rr)) +
  geom_ribbon(aes(ymin = low, ymax = high), fill = "#DCE3E8") +
  geom_hline(yintercept = 1, color = "#68737C", linewidth = .35, linetype = "dashed") +
  geom_vline(xintercept = reference, color = "#68737C", linewidth = .35, linetype = "dotted") +
  scale_x_continuous(breaks = scales::breaks_width(if (full) 10 else 5), expand = expansion(mult = .025)) +
  scale_y_log10(breaks = rr_ticks,
                labels = scales::label_number(accuracy = .01)) +
  labs(x = temp_label, y = "OHCA admission count ratio") +
  theme_classic(base_size = 10, base_family = "sans") +
  theme(axis.title.x = element_text(margin = margin(t = 7)),
        axis.title.y = element_text(margin = margin(r = 8)),
        axis.text = element_text(color = "#21272B"),
        axis.line = element_line(color = "#303840", linewidth = .35),
        axis.ticks = element_line(color = "#303840", linewidth = .35),
        axis.ticks.length = grid::unit(1.5, "mm"),
        plot.margin = margin(11, 12, 9, 11))
figure <- figure + geom_line(color = "#142734", linewidth = .85, lineend = "round")
dir.create(dirname(stem), recursive = TRUE, showWarnings = FALSE)
height <- 3.8
if (length(args) == 3L) {
  dist <- read.csv(file.path(args[1L], "temperature_distributions.csv"))
  groups <- c("ohca_admissions", "county_days")
  model_sites <- unique(unlist(strsplit(curve$sites, "+", fixed = TRUE)))
  # Compare the two distributions within the same sites, even for mixed returns.
  matched <- Reduce(intersect, c(list(model_sites), lapply(groups, function(g) dist$site[dist$population == g])))
  if (!length(matched)) stop("No sites contributed both temperature distributions.")
  dist <- subset(dist, site %in% matched & population %in% groups)
  stopifnot(all(is.finite(dist$temp_c)), all(is.finite(dist$observations) & dist$observations > 0))
  # Fit to all temperatures before zooming. Neither curve is renormalized within the DLNM range.
  bw <- 1.5
  # Use the same evaluation grid as the site-specific density figure.
  site_curves <- read.csv(file.path(args[1L], "site_curves.csv"))
  bounds <- range(dist$temp_c, site_curves$temp_c, curve$temp_c) + c(-3, 3) * bw
  dens <- do.call(rbind, lapply(groups, function(g) {
    d <- aggregate(observations ~ temp_c, dist[dist$population == g, ], sum)
    n <- sum(d$observations)
    k <- density(d$temp_c, weights = d$observations / n, bw = bw,
                 from = bounds[1L], to = bounds[2L], n = 512L)
    data.frame(population = g, temp_c = k$x, density = k$y, n = n)
  }))
  write.csv(dens, paste0(stem, "_densities.csv"), row.names = FALSE)
  message("Density sites: ", paste(matched, collapse = ", "))
  ink <- "#172B3A"
  orange <- "#B84A21"
  key <- c("OHCA admissions", "Hospital county days")
  panel_theme <- theme(plot.title = element_text(face = "bold", colour = ink, size = 10.5,
                                              margin = margin(b = 6)),
                       plot.title.position = "plot", axis.title = element_text(colour = ink),
                       plot.margin = margin(8, 12, 5, 10),
                       legend.position = "top", legend.key.width = grid::unit(10, "mm"),
                       legend.text = element_text(size = 9), legend.margin = margin(0, 0, 3, 0),
                       legend.box.spacing = grid::unit(2, "pt"))
  top <- figure + labs(title = "(A)  Pooled OHCA admissions") + panel_theme
  if (full) top <- top + coord_cartesian(xlim = bounds)
  bottom <- ggplot(dens, aes(temp_c, density)) +
    geom_area(data = subset(dens, population == "ohca_admissions"), stat = "identity",
              position = "identity", fill = orange, alpha = .09) +
    geom_vline(xintercept = reference, colour = "#68737C",
               linewidth = .35, linetype = "dotted") +
    geom_line(aes(colour = population, linetype = population), linewidth = .8, lineend = "round") +
    scale_color_manual(NULL, limits = groups, values = c(orange, "#156A83"), labels = key) +
    scale_linetype_manual(NULL, limits = groups, values = c("solid", "42"), labels = key) +
    scale_x_continuous(breaks = scales::breaks_width(if (full) 10 else 5), expand = expansion(mult = .025)) +
    scale_y_continuous(breaks = seq(0, .04, .01), labels = scales::label_number(accuracy = .01),
                       limits = c(0, NA), expand = expansion(mult = c(0, .09))) +
    coord_cartesian(xlim = if (full) bounds else range(curve$temp_c)) +
    labs(title = "(B)  Temperature distributions", x = temp_label, y = "Density") +
    figure$theme + panel_theme
  figure <- patchwork::wrap_plots(top, bottom, ncol = 1, heights = c(1.30, 1))
  height <- if (full) 7.35 else 6.9
}
write.csv(curve, paste0(stem, ".csv"), row.names = FALSE)
ggsave(paste0(stem, ".png"), figure, width = 7, height = height, dpi = 300, bg = "white")
ggsave(paste0(stem, ".pdf"), figure, width = 7, height = height, bg = "white", device = cairo_pdf)
ggsave(paste0(stem, ".tiff"), figure, width = 7, height = height, dpi = 1200, bg = "white",
       device = "tiff", type = "cairo", compression = "lzw")
