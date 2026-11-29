#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(arrow)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(sf)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L)
  stop("Usage: Rscript code/post_processing/plot_study_sites_exposures.R DAYMET_COUNTY_SHP LGHAP_COUNTY_SHP OUTPUT_STEM")
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
root <- dirname(dirname(dirname(normalizePath(script))))
stem <- args[3L]
exposome <- file.path(root, "exposome")
start <- as.Date("2018-01-01")
end <- as.Date("2024-12-31")

county_average <- function(files, id, measurement) {
  open_dataset(files, format = "parquet") |>
    filter(date >= start, date <= end) |>
    select(geoid = all_of(id), exposure = all_of(measurement)) |>
    collect() |>
    filter(is.finite(exposure)) |>
    group_by(geoid) |>
    summarise(value = mean(exposure), days = n(), .groups = "drop")
}
tmax <- county_average(file.path(exposome, "daymet_county_tmax_2018_2024_conus.parquet"), "geoid", "tmax_mean_c") |>
  rename(tmax_c = value, tmax_days = days)
rmax <- county_average(file.path(exposome, "daymet_county_rmax_2018_2024.parquet"), "geoid", "rmax_mean_pct") |>
  rename(rmax_pct = value, rmax_days = days)
pm_files <- file.path(exposome, "lghap_pm25_county", sprintf("lghap_pm25_county_daily_%d.parquet", 2018:2024))
stopifnot(all(file.exists(pm_files)))
pm <- county_average(pm_files, "county_fips", "pm25_ug_m3") |>
  rename(pm25_ug_m3 = value, pm25_days = days)
stopifnot(all(tmax$tmax_days <= as.integer(end - start) + 1),
          all(rmax$rmax_days <= as.integer(end - start) + 1),
          all(pm$pm25_days <= as.integer(end - start) + 1))

read_counties <- function(path) {
  counties <- st_read(path, quiet = TRUE) |>
    filter(as.integer(STATEFP) <= 56L, !STATEFP %in% c("02", "15")) |>
    transmute(geoid = GEOID, state_fips = STATEFP, county_name = NAME) |>
    st_transform(5070) |>
    st_make_valid()
  stopifnot(nrow(counties) > 3000L, !anyDuplicated(counties$geoid))
  counties
}
weather_counties <- read_counties(args[1L])
counties <- read_counties(args[2L])
# Dissolve the original shared boundaries before simplifying.
states <- counties |>
  group_by(state_fips) |>
  summarise(.groups = "drop") |>
  st_simplify(dTolerance = 400, preserveTopology = TRUE)
weather_mapped <- weather_counties |>
  st_simplify(dTolerance = 300, preserveTopology = TRUE) |>
  left_join(tmax, by = "geoid", relationship = "one-to-one") |>
  left_join(rmax, by = "geoid", relationship = "one-to-one")
pm_mapped <- counties |>
  st_simplify(dTolerance = 300, preserveTopology = TRUE) |>
  left_join(pm, by = "geoid", relationship = "one-to-one")

crosswalk <- readr::read_csv(file.path(root, "reference", "clif_hospital_geography.csv"),
                             col_types = readr::cols(.default = readr::col_character()))
hospital_counties <- distinct(crosswalk, geoid = hospital_county_fips)
stopifnot(all(hospital_counties$geoid %in% counties$geoid))
primary_counties <- crosswalk |>
  arrange(site_name, as.numeric(hospital_number)) |>
  distinct(site_name, .keep_all = TRUE) |>
  transmute(site_name, hospital = hospital_full_name, geoid = hospital_county_fips)
labels <- tibble::tribble(
  ~site_name, ~label, ~dx, ~dy,
  "Emory", "Emory", -95000, -230000,
  "JHU", "Johns Hopkins", 85000, -140000,
  "Michigan", "Michigan", 125000, 145000,
  "NU", "Northwestern, Rush\nand UChicago", -245000, -125000,
  "OHSU", "OHSU", 125000, 75000,
  "Penn", "Penn", 100000, 175000,
  "UCSF", "UCSF", 120000, -145000,
  "UMN", "Minnesota", -90000, 180000
)
mapped_sites <- semi_join(counties, primary_counties, by = "geoid")
coords <- st_coordinates(st_point_on_surface(st_geometry(mapped_sites)))
site_points <- tibble(geoid = mapped_sites$geoid, x = coords[, 1], y = coords[, 2])
site_text <- left_join(primary_counties, labels, by = "site_name") |>
  filter(!is.na(label)) |>
  left_join(site_points, by = "geoid") |>
  mutate(label_x = x + dx, label_y = y + dy, align = if_else(dx > 0, 0, 1))

bounds <- st_bbox(counties)
map_coord <- coord_sf(xlim = bounds[c("xmin", "xmax")] + c(-55000, 125000),
                      ylim = bounds[c("ymin", "ymax")] + c(-35000, 75000), expand = FALSE,
                      datum = NA, clip = "off")
map_theme <- theme_void(base_size = 11) +
  theme(plot.title = element_text(face = "bold", color = "#172B3A", size = 13, margin = margin(b = 4)),
        plot.margin = margin(5, 11, 4, 10),
        legend.position = "bottom", legend.title.position = "top",
        legend.title = element_text(face = "bold"), legend.text = element_text(size = 9))
state_lines <- geom_sf(data = states, fill = NA, color = "#233D4E", linewidth = .25, alpha = .45)

sites_map <- ggplot() +
  geom_sf(data = states, fill = "#EAF0F2", color = NA) +
  geom_sf(data = semi_join(counties, hospital_counties, by = "geoid"),
          fill = "#65A9A9", color = NA) +
  state_lines +
  geom_segment(data = site_text, aes(x, y, xend = label_x, yend = label_y),
               color = "#4E6976", linewidth = .27) +
  geom_point(data = site_points, aes(x, y), shape = 21, size = 2.5,
             fill = "#086B71", color = "white", stroke = .45) +
  geom_text(data = site_text, aes(label_x, label_y, label = label, hjust = align),
            vjust = .5, lineheight = .88, size = 3.15, color = "#172B3A", fontface = "bold") +
  map_coord + labs(title = "(A)  CLIF study sites") + map_theme

exposure_map <- function(data, value, title, unit, palette, breaks) {
  ggplot(data) +
    geom_sf(aes(fill = .data[[value]]), color = NA) +
    state_lines +
    scale_fill_gradientn(colors = palette, breaks = breaks, na.value = "#E2E5E8",
      name = unit, guide = guide_colorbar(barwidth = grid::unit(50, "mm"), barheight = grid::unit(2.8, "mm"),
                                         title.position = "top", title.hjust = .5)) +
    map_coord + labs(title = title) + map_theme
}
temperature_map <- exposure_map(weather_mapped, "tmax_c", "(B)  Mean daily maximum temperature", "°C",
                                c("#274666", "#5589A0", "#F6E8B9", "#DC8C53", "#952D36"),
                                scales::breaks_width(5))
humidity_map <- exposure_map(weather_mapped, "rmax_pct", "(C)  Mean daily maximum relative humidity", "%",
                             c("#FFFFD9", "#A9DDB7", "#49A8A8", "#1B6B99", "#133A60"),
                             scales::breaks_width(10))
pollution_map <- exposure_map(pm_mapped, "pm25_ug_m3", expression(bold("(D)  Mean daily " * "PM"[2.5])), "µg/m³",
                               c("#FAEED1", "#EDBD82", "#CA7F80", "#8E4879", "#482659"),
                               scales::breaks_width(2))
figure <- ((sites_map | temperature_map) / (humidity_map | pollution_map)) +
  plot_annotation(
    title = "CLIF study sites and county-level exposures",
    theme = theme(plot.title = element_text(face = "bold", size = 20, color = "#172B3A"),
                  plot.margin = margin(12, 14, 10, 12)))
dir.create(dirname(stem), recursive = TRUE, showWarnings = FALSE)
readr::write_csv(full_join(st_drop_geometry(weather_mapped), st_drop_geometry(pm_mapped),
                           by = c("geoid", "state_fips"), suffix = c("_daymet", "_lghap")),
                 paste0(stem, "_county_values.csv"))
readr::write_csv(left_join(primary_counties, site_points, by = "geoid"), paste0(stem, "_site_counties.csv"))
ggsave(paste0(stem, ".png"), figure, width = 12.2, height = 8.8, dpi = 200, bg = "white")
ggsave(paste0(stem, ".pdf"), figure, width = 12.2, height = 8.8, bg = "white", device = cairo_pdf)
