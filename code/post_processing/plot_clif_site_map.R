#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(sf)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L)
  stop("Usage: Rscript code/post_processing/plot_clif_site_map.R US_COUNTY_SHP OUTPUT_STEM")
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
root <- dirname(dirname(dirname(normalizePath(script))))

# CLIF cohort dashboard active roster adds Cornell, Sunnybrook, and MIMIC-IV
# (BIDMC) to the ten systems in the OHCA study crosswalk.
study_counties <- readr::read_csv(file.path(root, "reference", "clif_hospital_geography.csv"),
                                  col_types = readr::cols(.default = readr::col_character()))
primary <- study_counties |>
  arrange(site_name, as.numeric(hospital_number)) |>
  distinct(site_name, .keep_all = TRUE) |>
  transmute(site_name, geoid = hospital_county_fips) |>
  bind_rows(tibble::tribble(
    ~site_name, ~geoid,
    "Cornell", "36061",
    "MIMIC", "25025"
  ))

counties <- st_read(args[1L], quiet = TRUE) |>
  filter(as.integer(STATEFP) <= 56L, !STATEFP %in% c("02", "15")) |>
  transmute(geoid = GEOID, state = STATEFP) |>
  st_transform(5070) |>
  st_make_valid()
states <- counties |>
  group_by(state) |>
  summarise(.groups = "drop") |>
  st_simplify(dTolerance = 400, preserveTopology = TRUE)

county_points <- semi_join(counties, primary, by = "geoid")
stopifnot(all(primary$geoid %in% county_points$geoid))
coords <- st_coordinates(st_point_on_surface(st_geometry(county_points)))
site_points <- tibble(geoid = county_points$geoid, x = coords[, 1], y = coords[, 2])
# Approximate campus locations at the scale of the continental map.
campuses <- tibble::tribble(
  ~site_name, ~lon, ~lat,
  "Sunnybrook", -79.38, 43.72,
  "Colorado", -104.84, 39.75
) |>
  st_as_sf(coords = c("lon", "lat"), crs = 4269) |>
  st_transform(5070)
campus_coords <- st_coordinates(campuses)
sites <- left_join(primary, site_points, by = "geoid") |>
  select(-geoid) |>
  bind_rows(tibble(site_name = campuses$site_name, x = campus_coords[, 1], y = campus_coords[, 2]))
stopifnot(nrow(sites) == 14L, !anyDuplicated(sites$site_name), all(is.finite(sites$x) & is.finite(sites$y)))

label_offsets <- tibble::tribble(
  ~site_name, ~label, ~dx, ~dy,
  "Emory", "Emory", -105000, -205000,
  "JHU", "Johns Hopkins", 185000, -225000,
  "Michigan", "Michigan", -140000, 125000,
  "NU", "Northwestern, Rush\nand UChicago", -205000, -175000,
  "OHSU", "OHSU", 120000, 85000,
  "Penn", "Penn", 290000, -95000,
  "UCSF", "UCSF", 120000, -140000,
  "UMN", "Minnesota", -115000, 160000,
  "Cornell", "Weill Cornell", 245000, 50000,
  "MIMIC", "MIMIC-IV (BIDMC)", 145000, 180000,
  "Sunnybrook", "Sunnybrook", 100000, 200000,
  "Colorado", "Colorado", -100000, -120000
)
site_text <- inner_join(sites, label_offsets, by = "site_name") |>
  mutate(label_x = x + dx, label_y = y + dy, align = if_else(dx > 0, 0, 1))
stopifnot(nrow(site_text) == nrow(distinct(sites, x, y)))

canada <- maps::map("world", regions = "^Canada", fill = TRUE, plot = FALSE) |>
  st_as_sf() |>
  st_transform(5070)
panel_limits <- st_bbox(counties)
campus_counties <- st_filter(counties, campuses)$geoid
highlighted <- unique(c(study_counties$hospital_county_fips, primary$geoid, campus_counties))
p <- ggplot() +
  geom_sf(data = canada, fill = "#F4F6F7", color = "#C0CCD3", linewidth = .23) +
  geom_sf(data = states, fill = "#EAF0F2", color = NA) +
  geom_sf(data = filter(counties, geoid %in% highlighted), fill = "#65A9A9", color = NA) +
  geom_sf(data = states, fill = NA, color = "#233D4E", linewidth = .33, alpha = .52) +
  geom_segment(data = site_text, aes(x, y, xend = label_x, yend = label_y),
               color = "#4E6976", linewidth = .32) +
  geom_point(data = distinct(sites, x, y), aes(x, y), shape = 21, size = 3.3,
             fill = "#086B71", color = "white", stroke = .55) +
  geom_text(data = site_text, aes(label_x, label_y, label = label, hjust = align),
            vjust = .5, lineheight = .88, size = 3.8, color = "#172B3A", fontface = "bold") +
  coord_sf(xlim = panel_limits[c("xmin", "xmax")] + c(-55000, 790000),
           ylim = panel_limits[c("ymin", "ymax")] + c(-35000, 65000),
           expand = FALSE, datum = NA) +
  labs(title = "CLIF consortium sites") +
  theme_void() +
  theme(plot.title = element_text(face = "bold", color = "#172B3A", size = 21, margin = margin(b = 10)),
        plot.margin = margin(15, 17, 12, 15))

dir.create(dirname(args[2L]), recursive = TRUE, showWarnings = FALSE)
ggsave(paste0(args[2L], ".png"), p, width = 11, height = 6.6, dpi = 230, bg = "white")
ggsave(paste0(args[2L], ".pdf"), p, width = 11, height = 6.6, bg = "white", device = cairo_pdf)
