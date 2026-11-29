#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(arrow)
  library(dplyr)
})

args <- commandArgs(trailingOnly = TRUE)
if (!length(args)) stop("Usage: Rscript code/post_processing/audit_hospital_exposures.R OUTPUT_DIR [SITE_LINKAGE_CSV ...]")
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
root <- dirname(dirname(dirname(normalizePath(script))))
out <- args[1L]
geo <- readr::read_csv(file.path(root, "reference", "clif_hospital_geography.csv"),
                       col_types = readr::cols(.default = readr::col_character()))
stopifnot(all(grepl("^[0-9]{5}$", geo$hospital_county_fips)),
          all(!is.na(geo$hospital_id)),
          !anyDuplicated(select(mutate(geo, hospital_id = tolower(trimws(hospital_id))), site_name, hospital_id)))
counties <- sort(unique(geo$hospital_county_fips))
days <- seq(as.Date("2018-01-01"), as.Date("2024-12-31"), by = "day")

coverage <- function(files, fips, value, label, lag = 0L) {
  dates <- days - lag
  first <- min(dates)
  last <- max(dates)
  observed <- open_dataset(files, format = "parquet") |>
    select(county_fips = all_of(fips), date, value = all_of(value)) |>
    filter(county_fips %in% counties, date >= first, date <= last) |>
    collect()
  stopifnot(!anyDuplicated(select(observed, county_fips, date)))
  tidyr::expand_grid(county_fips = counties, date = dates) |>
    left_join(observed, by = c("county_fips", "date"), relationship = "one-to-one") |>
    group_by(county_fips) |>
    summarise(exposure = label, days_available = sum(is.finite(value)), days_expected = length(dates),
              missing_exposure_dates = paste(date[!is.finite(value)], collapse = "|"), .groups = "drop")
}

exposome <- file.path(root, "exposome")
files <- list(tmax = "daymet_county_tmax_2018_2024_conus.parquet", rmax = "daymet_county_rmax_2018_2024.parquet")
check_weather <- function(lag) {
  suffix <- if (lag == 0L) "admission_day" else "preceding_day"
  bind_rows(coverage(file.path(exposome, files$tmax), "geoid", "tmax_mean_c", paste0("tmax_", suffix), lag),
            coverage(file.path(exposome, files$rmax), "geoid", "rmax_mean_pct", paste0("rmax_", suffix), lag))
}
pm <- file.path(exposome, "lghap_pm25_county", sprintf("lghap_pm25_county_daily_%d.parquet", 2018:2024))
exposure <- bind_rows(check_weather(0L), check_weather(1L),
                     coverage(pm, "county_fips", "pm25_ug_m3", "pm25_admission_day"))
available <- exposure |>
  select(-missing_exposure_dates, -days_expected) |>
  tidyr::pivot_wider(names_from = exposure, values_from = days_available, names_prefix = "days_")
audit <- left_join(geo, available, by = c("hospital_county_fips" = "county_fips"))

dir.create(out, recursive = TRUE, showWarnings = FALSE)
readr::write_csv(exposure, file.path(out, "county_exposure_days.csv"))
if (length(args) > 1L) {
  returns <- bind_rows(lapply(args[-1L], readr::read_csv, show_col_types = FALSE,
                            col_types = readr::cols(observed_hospital_ids = readr::col_character(),
                              matched_hospital_id = readr::col_character(), county_fips = readr::col_character())))
  stopifnot(!anyDuplicated(select(returns, site_name, observed_hospital_ids, matched_hospital_id,
                                 county_fips, hospital_linkage_status)))
  observed <- returns |>
    filter(hospital_linkage_status == "matched") |>
    group_by(site_name, hospital_id = matched_hospital_id, hospital_county_fips = county_fips) |>
    summarise(icu_admissions_id_confirmed = sum(n_icu_admissions),
              ohca_admissions_id_confirmed = sum(n_ohca_admissions), .groups = "drop")
  audit <- left_join(audit, observed, by = c("site_name", "hospital_id", "hospital_county_fips")) |>
    mutate(site_return_received = site_name %in% returns$site_name)
  readr::write_csv(returns, file.path(out, "observed_hospital_linkage.csv"))
}
readr::write_csv(audit, file.path(out, "hospital_crosswalk_exposure_audit.csv"))
