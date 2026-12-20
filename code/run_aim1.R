#!/usr/bin/env Rscript
# Fit site models or pool county-day CSVs and results-only RDS files.
args <- commandArgs(trailingOnly = TRUE)
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
root <- dirname(dirname(normalizePath(script)))
source(file.path(root, "code", "00_project_functions.R"))
ensure_user_library(root)
suppressPackageStartupMessages({
  library(arrow)
  library(dplyr)
  library(dlnm)
  library(splines)
  library(metafor)
})

source(file.path(root, "code", "aim1_subgroup_interactions.R"))
site_results <- length(args) > 0L && args[[1L]] == "--site-results"
if (length(args) < 2L || (site_results && length(args) != 3L)) {
  stop("Usage: Rscript code/run_aim1.R OUTPUT_DIR INPUT_CSV_OR_RDS ...\n",
       "       Rscript code/run_aim1.R --site-results OUTPUT_RDS COUNTY_DAY_CSV", call. = FALSE)
}
if (site_results) args <- args[-1L]
out <- args[[1L]]
paths <- args[-1L]
results_paths <- paths[grepl("[.]rds$", paths, ignore.case = TRUE)]
inputs <- setdiff(paths, results_paths)
stopifnot(!anyDuplicated(paths))
if (site_results && (length(inputs) != 1L || !grepl("[.]rds$", out, ignore.case = TRUE))) {
  stop("Site results require one county-day CSV and an output filename ending in .rds.")
}
geography <- read.csv(file.path(root, "reference/clif_hospital_geography.csv"),
                      colClasses = "character")
pm_path <- Sys.getenv("AIM1_PM25_CSV")
lghap_dir <- Sys.getenv("AIM1_LGHAP_DIR")
bundled_lghap_dir <- file.path(root, "exposome", "lghap_pm25_county")
if (nzchar(pm_path) && nzchar(lghap_dir)) stop("Set only one of AIM1_LGHAP_DIR and AIM1_PM25_CSV.")
if (!nzchar(pm_path) && !nzchar(lghap_dir)) {
  lghap_dir <- bundled_lghap_dir
}
historical_dir <- Sys.getenv("AIM1_HISTORICAL_DIR")
proxy_sites <- strsplit(Sys.getenv("AIM1_PROXY_SITES"), ",", fixed = TRUE)[[1L]]
cold <- 20
reference_temperatures <- 15:25
hot <- suppressWarnings(as.numeric(Sys.getenv("AIM1_HOT_C", unset = "30")))
if (!is.finite(hot) || hot <= cold) stop("AIM1_HOT_C must be a temperature above 20 C.")
temp_basis <- list(fun = "ns", knots = c(0, 15, 25), Boundary.knots = c(-40, 45))

read_panel <- function(path) {
  fields <- names(read.csv(path, nrows = 0))
  d <- read.csv(path, colClasses = if ("county_fips" %in% fields) c(county_fips = "character") else NA)
  stopifnot(length(unique(d$site_name)) == 1L, !anyNA(d$site_name))
  site <- d$site_name[[1L]]
  mapping <- filter(geography, site_name == site)
  counties <- unique(mapping$hospital_county_fips)
  if (!length(counties)) stop("Missing crosswalk for ", site)
  legacy <- !"county_fips" %in% names(d)
  if (legacy && length(counties) > 1L && !site %in% proxy_sites) {
    stop(site, " requires a county-day export. A flagship-county pilot can be enabled via AIM1_PROXY_SITES.")
  }
  d$source <- if (!legacy) "county_export" else if (length(counties) == 1L)
    "archived_single_county" else "archived_flagship_proxy"
  if (legacy) d$county_fips <- counties[[1L]]
  stopifnot(all(d$county_fips %in% counties))
  d$date <- as.Date(d$admission_date, format = "%Y-%m-%d")
  stopifnot(!anyNA(d$date), !anyDuplicated(d[c("county_fips", "date")]))
  d$historical_tmax <- if ("tmax_mean_c" %in% names(d)) d$tmax_mean_c else NA_real_
  d$historical_rmax <- if ("rmax_mean_pct" %in% names(d)) d$rmax_mean_pct else NA_real_
  if (!"ohca_ed_admissions" %in% names(d)) d$ohca_ed_admissions <- NA_real_
  for (col in c("ohca_admissions", "n_icu_admissions", "ohca_ed_admissions")) {
    stopifnot(is.numeric(d[[col]]) || all(is.na(d[[col]])),
              all(is.na(d[[col]]) | (is.finite(d[[col]]) & d[[col]] >= 0 & d[[col]] == floor(d[[col]]))))
  }
  stopifnot(!any(d$ohca_admissions > d$n_icu_admissions, na.rm = TRUE),
            !any(d$ohca_ed_admissions > d$ohca_admissions, na.rm = TRUE))
  system_dates <- unique(d$date[!is.na(d$n_icu_admissions) & d$n_icu_admissions > 0])
  coverage_path <- paste0(path, ".coverage.csv")
  has_coverage <- file.exists(coverage_path)
  if (has_coverage) {
    calendar <- read.csv(coverage_path, colClasses = "character") |>
      transmute(site_name, county_fips, date = as.Date(admission_date),
                site_status = if_else(is.na(site_status) | trimws(site_status) == "",
                                      "unknown", tolower(trimws(site_status))))
    keys <- c("county_fips", "date")
    stopifnot(nrow(calendar) > 0L, all(calendar$site_name == site), !anyNA(calendar$date),
              all(calendar$county_fips %in% counties), !anyDuplicated(select(calendar, all_of(keys))),
              all(calendar$site_status %in% c("unknown", "reporting", "incomplete", "not_reporting", "inactive")),
              nrow(anti_join(d, calendar, by = keys)) == 0L)
    dates <- seq(min(calendar$date), max(calendar$date), by = "day")
    stopifnot(nrow(calendar) == length(dates) * n_distinct(calendar$county_fips))
    calendar <- select(calendar, -site_name)
  } else {
    calendar <- d |>
      group_by(county_fips) |>
      reframe(date = seq(min(date), max(date), by = "day")) |>
      mutate(site_status = "unknown")
  }
  panel <- left_join(calendar, d, by = c("county_fips", "date")) |>
    mutate(site_name = site, source = d$source[[1L]],
           inferred_zero = !has_coverage & !legacy & is.na(admission_date) & date %in% system_dates,
           confirmed_zero = site_status == "reporting" & is.na(admission_date),
           across(c(n_icu_admissions, ohca_admissions, ohca_ed_admissions),
                  ~ ifelse(inferred_zero | confirmed_zero, 0, .x))) |>
    select(site_name, county_fips, date, source, site_status, inferred_zero, confirmed_zero,
           n_icu_admissions, ohca_admissions,
           ohca_ed_admissions, historical_tmax, historical_rmax)
  historical_path <- file.path(historical_dir, paste0(site, "_ohca_icu_admission_rate_daily_timeseries.csv"))
  if (!legacy && nzchar(historical_dir) && file.exists(historical_path)) {
    old <- read.csv(historical_path) |>
      transmute(date = as.Date(admission_date), historical_tmax = tmax_mean_c,
                historical_rmax = rmax_mean_pct)
    stopifnot(!anyNA(old$date), !anyDuplicated(old$date))
    panel <- left_join(select(panel, -historical_tmax, -historical_rmax), old, by = "date")
  }
  panel
}

load_aim1_panels <- function(inputs) {
  if (!length(inputs)) return(list(panels = list(), pm_files = character()))
  panels <- lapply(inputs, read_panel)
  stopifnot(!anyDuplicated(vapply(panels, function(x) x$site_name[[1L]], character(1))))
  county_codes <- unique(unlist(lapply(panels, function(x) x$county_fips)))
  read_weather <- function(file, column) {
    weather <- open_dataset(file.path(root, "exposome", file)) |>
      filter(geoid %in% county_codes) |>
      select(geoid, date, all_of(column)) |>
      collect() |>
      rename(county_fips = geoid)
    stopifnot(!anyDuplicated(weather[c("county_fips", "date")]))
    weather
  }
  weather <- full_join(
    read_weather("daymet_county_tmax_2018_2024_conus.parquet", "tmax_mean_c"),
    read_weather("daymet_county_rmax_2018_2024.parquet", "rmax_mean_pct"),
    by = c("county_fips", "date")
  )
  pm_columns <- c("county_fips", "date", "pm25_ug_m3")
  if (nzchar(lghap_dir)) {
    study_years <- sort(unique(unlist(lapply(panels, function(d) format(d$date, "%Y")))))
    pm_files <- file.path(lghap_dir, paste0("lghap_pm25_county_daily_", study_years, ".parquet"))
    missing_files <- pm_files[!file.exists(pm_files)]
    if (length(missing_files)) {
      stop("Missing daily LGHAP release files: ", paste(basename(missing_files), collapse = ", "))
    }
    pm <- bind_rows(lapply(pm_files, function(path) {
      open_dataset(path, format = "parquet") |>
        filter(county_fips %in% county_codes) |>
        select(all_of(pm_columns)) |>
        collect()
    }))
  } else {
    pm_files <- pm_path
    pm <- read.csv(pm_path, colClasses = c(county_fips = "character"))
  }
  if (!all(pm_columns %in% names(pm))) stop("PM2.5 input requires county_fips, date, and pm25_ug_m3.")
  pm$date <- as.Date(pm$date, format = "%Y-%m-%d")
  stopifnot(is.numeric(pm$pm25_ug_m3), !anyNA(pm$date), !anyNA(pm$county_fips),
            all(grepl("^[0-9]{5}$", pm$county_fips)),
            !anyDuplicated(select(pm, county_fips, date)),
            all(is.na(pm$pm25_ug_m3) | (is.finite(pm$pm25_ug_m3) & pm$pm25_ug_m3 >= 0)))
  if (!any(pm$county_fips %in% county_codes & !is.na(pm$pm25_ug_m3))) {
    stop("PM2.5 input contains no concentrations for the analysis counties.")
  }
  weather <- left_join(weather, select(pm, all_of(pm_columns)), by = c("county_fips", "date"))
  panels <- lapply(panels, function(d) {
    d |>
      left_join(weather, by = c("county_fips", "date")) |>
      arrange(county_fips, date) |>
      mutate(time_index = as.numeric(date - min(date)), year = factor(format(date, "%Y")),
             month = format(date, "%m"), dow = factor(format(date, "%u")),
             match_id = interaction(county_fips, year, month, dow),
             observed = !is.na(ohca_admissions) & !is.na(n_icu_admissions) &
               site_status %in% c("reporting", "unknown"))
  })
  list(panels = panels, pm_files = pm_files)
}
loaded <- load_aim1_panels(inputs)
panels <- loaded$panels
pm_files <- loaded$pm_files

pm_models <- c("pm25_matched_baseline", "pm25_adjusted")
specs <- data.frame(
  model = c("ohca_count", "ohca_count_positive_icu", "icu_offset", "all_icu_count",
            "lag_0_1", "lag_0_2", "lag_1_5", "lag_0_10",
            "time_df3", "time_df6", "historical_weather", "local_percentiles",
            "case_crossover", "ed_pathway", pm_models),
  stringsAsFactors = FALSE
)
aim1_input_hashes <- function(paths) {
  text_copy <- tempfile()
  on.exit(unlink(text_copy))
  vapply(paths, function(path) {
    if (grepl("[.](R|csv)$", path)) {
      lines <- readLines(path, warn = FALSE, encoding = "UTF-8")
      # Hash the same source text on LF and CRLF checkouts.
      connection <- file(text_copy, open = "wb")
      tryCatch(writeLines(lines, connection, useBytes = TRUE), finally = close(connection))
      path <- text_copy
    }
    unname(tools::md5sum(path))
  }, character(1), USE.NAMES = FALSE)
}
signature <- NULL
if (site_results || length(results_paths)) {
  uses_bundled_lghap <- FALSE
  if (!nzchar(pm_path)) {
    lghap_paths <- normalizePath(c(lghap_dir, bundled_lghap_dir), winslash = "/", mustWork = TRUE)
    if (.Platform$OS.type == "windows") lghap_paths <- tolower(lghap_paths)
    uses_bundled_lghap <- lghap_paths[[1L]] == lghap_paths[[2L]]
  }
  if (nzchar(historical_dir) || !uses_bundled_lghap) {
    stop("Model-results pooling requires the bundled weather and LGHAP files.")
  }
  signature_files <- c(
    "code/run_aim1.R", "code/aim1_subgroup_interactions.R", "code/01_build_ohca_cohort.R",
    "code/00_project_functions.R", "code/aim1_hospital_county_export.R",
    "reference/clif_hospital_geography.csv",
    "exposome/daymet_county_tmax_2018_2024_conus.parquet",
    "exposome/daymet_county_rmax_2018_2024.parquet",
    sprintf("exposome/lghap_pm25_county/lghap_pm25_county_daily_%d.parquet", 2018:2024)
  )
  hashes <- aim1_input_hashes(file.path(root, signature_files))
  stopifnot(!anyNA(hashes))
  signature <- list(hot_c = hot, reference_c = cold, files = setNames(hashes, signature_files))
}

local_sites <- vapply(panels, function(panel) panel$site_name[[1L]], character(1))
# Share an explicit allowlist of summaries. Never serialize the fit or the daily panel.
fit_fields <- c("estimates", "coefficients", "covariance", "reference_sensitivity",
                "partial_lags", "individual_lags", "temperature_support", "temp_range")
if (length(results_paths)) source(file.path(root, "code", "aim1_signature_compat.R"))
read_site_results <- function(path) {
  result <- readRDS(path)
  site <- result$site
  if (!identical(result$format_version, 1L) || length(site) != 1L ||
      !site %in% geography$site_name ||
      !aim1_signatures_compatible(result$signature, signature, site, geography, root)) {
    stop("Incompatible Aim 1 site results: ", path, ". Check the release, exposure files and target temperature.")
  }
  model_labels <- vapply(result$fits, function(fit) {
    stopifnot(identical(names(fit), fit_fields), nrow(fit$estimates) == 1L,
              identical(fit$estimates$site, site), identical(fit$estimates$source, "county_export"),
              length(fit$coefficients) == length(temp_basis$knots) + 1L,
              identical(dim(fit$covariance), rep(length(fit$coefficients), 2L)))
    fit$estimates$model
  }, character(1))
  stopifnot(all(model_labels %in% specs$model), !anyDuplicated(model_labels),
            all(result$status$site == site), all(result$coverage$site_name == site),
            all(result$subgroups$subgroup_site_estimates$site == site),
            all(result$subgroups$subgroup_model_status$site == site))
  result
}

returned <- lapply(results_paths, read_site_results)
returned_sites <- vapply(returned, "[[", character(1), "site")
all_sites <- c(local_sites, returned_sites)
if (anyDuplicated(all_sites)) {
  stop("Supply exactly one Aim 1 return per site and temperature: ",
       paste(unique(all_sites[duplicated(all_sites)]), collapse = ", "))
}
# Match the command-line site order in output labels and meta-analyses.
sites_in_order <- all_sites[match(paths, c(inputs, results_paths))]
if (site_results &&
    (any(panels[[1L]]$source != "county_export") || !file.exists(paste0(inputs, ".coverage.csv")))) {
  stop("Site results require the current county-day export and its reviewed coverage calendar.")
}

fit_site <- function(d, model) {
  lag <- switch(model, lag_0_1 = c(0, 1), lag_0_2 = c(0, 2),
                lag_1_5 = c(1, 5), lag_0_10 = c(0, 10), c(0, 5))
  lag_basis <- if (diff(lag) <= 2) list(fun = "integer") else
    list(fun = "ns", knots = lag[1] + diff(lag) * 0.4, Boundary.knots = lag)
  df_year <- switch(model, time_df3 = 3L, time_df6 = 6L, 4L)
  temperature <- if (model == "historical_weather") d$historical_tmax else d$tmax_mean_c
  humidity <- if (model == "historical_weather") d$historical_rmax else d$rmax_mean_pct
  outcome <- switch(model, all_icu_count = d$n_icu_admissions,
                    ed_pathway = d$ohca_ed_admissions, d$ohca_admissions)
  if (!any(is.finite(temperature)) || !any(is.finite(outcome))) stop("Required input unavailable")
  cb <- crossbasis(temperature, lag = lag, group = factor(d$county_fips),
                   argvar = temp_basis, arglag = lag_basis)
  keep <- d$observed & complete.cases(cb, humidity, outcome)
  if (model %in% c("icu_offset", "ohca_count_positive_icu")) keep <- keep & d$n_icu_admissions > 0
  if (model %in% pm_models)
    keep <- keep & !is.na(d$pm25_ug_m3)
  if (!any(keep) || sum(outcome[keep]) == 0) stop("No eligible event days")
  x <- d[keep, , drop = FALSE]
  x$y <- outcome[keep]
  x$humidity <- humidity[keep]
  cb_names <- paste0("temperature_", seq_len(ncol(cb)))
  x[cb_names] <- as.data.frame(unclass(cb)[keep, , drop = FALSE])
  rhs <- c(cb_names, "ns(humidity, df = 3)")
  if (model == "case_crossover") {
    if (!requireNamespace("fixest", quietly = TRUE)) stop("fixest required for case-crossover")
    f <- as.formula(paste("y ~", paste(rhs, collapse = " + "), "| match_id"))
    fit <- fixest::fepois(f, data = x, vcov = ~match_id, notes = FALSE)
    used <- fixest::obs(fit)
  } else {
    rhs <- c(rhs, sprintf("ns(time_index, df = %d)", df_year * nlevels(droplevels(x$year))))
    if (nlevels(droplevels(x$year)) > 1L) rhs <- c(rhs, "year")
    rhs <- c(rhs, "dow")
    if (length(unique(x$county_fips)) > 1L) rhs <- c(rhs, "factor(county_fips)")
    if (model == "icu_offset") rhs <- c(rhs, "offset(log(n_icu_admissions))")
    if (model == "pm25_adjusted") rhs <- c(rhs, "ns(pm25_ug_m3, df = 3)")
    f <- reformulate(rhs, response = "y")
    fit <- glm(f, data = x, family = quasipoisson(), na.action = na.fail)
    if (!fit$converged || anyNA(coef(fit))) stop("Model failed to converge or has aliased coefficients")
    used <- seq_len(nrow(x))
  }
  if (!all(cb_names %in% names(coef(fit)))) stop("Temperature basis not estimable")
  reduced <- crossreduce(cb, coef = coef(fit)[cb_names],
                         vcov = vcov(fit)[cb_names, cb_names],
                         model.link = "log", cen = cold)
  x <- x[used, , drop = FALSE]
  exposure_index <- match(paste(x$county_fips, x$date - lag[1]),
                          paste(d$county_fips, d$date))
  temp <- temperature[exposure_index]
  ref <- cold
  high <- hot
  if (model == "local_percentiles") {
    z <- temperature[d$observed & is.finite(temperature)]
    ref <- median(z)
    high <- as.numeric(quantile(z, .95))
  }
  near_hot <- sum(abs(temp - high) <= 1, na.rm = TRUE)
  temp_range <- range(temp, na.rm = TRUE)
  contrast_at <- function(reference_c) {
    basis <- do.call(ns, c(list(x = c(high, reference_c)), temp_basis[names(temp_basis) != "fun"]))
    contrast <- basis[1, , drop = FALSE] - basis[2, , drop = FALSE]
    estimate <- drop(contrast %*% coef(reduced))
    se <- sqrt(drop(contrast %*% vcov(reduced) %*% t(contrast)))
    near_ref <- sum(abs(temp - reference_c) <= 1, na.rm = TRUE)
    data.frame(reference_c, hot_c = high, near_ref, near_hot,
               supported = near_ref >= 10L && near_hot >= 10L &&
                 temp_range[1] <= reference_c && temp_range[2] >= high,
               log_rr = estimate, se, rr = exp(estimate),
               low = exp(estimate - 1.96 * se), high = exp(estimate + 1.96 * se))
  }
  primary_contrast <- contrast_at(ref)
  estimate <- primary_contrast$log_rr
  support <- primary_contrast$supported
  reference_sensitivity <- NULL
  if (model != "local_percentiles") {
    references <- reference_temperatures[reference_temperatures < high]
    reference_sensitivity <- cbind(
      site = d$site_name[[1L]], source = d$source[[1L]], model,
      lag_min = lag[1], lag_max = lag[2], n_days = nrow(x),
      bind_rows(lapply(references, contrast_at))
    )
  }
  partial <- NULL
  daily <- NULL
  if (identical(lag, c(0, 5))) {
    cumulative <- crosspred(cb, coef = coef(fit)[cb_names],
                            vcov = vcov(fit)[cb_names, cb_names],
                            model.link = "log", at = high, cen = ref, cumul = TRUE)
    stopifnot(isTRUE(all.equal(unname(cumulative$cumfit[1, 6]), estimate, tolerance = 1e-8)))
    partial <- data.frame(site = d$site_name[[1L]], source = d$source[[1L]], model,
                          lag_max = 0:5, reference_c = ref, hot_c = high, supported = support,
                          log_rr = as.numeric(cumulative$cumfit),
                          se = as.numeric(cumulative$cumse),
                          rr = as.numeric(cumulative$cumRRfit),
                          low = as.numeric(cumulative$cumRRlow),
                          high = as.numeric(cumulative$cumRRhigh))
    daily <- transform(partial,
                       log_rr = as.numeric(cumulative$matfit),
                       se = as.numeric(cumulative$matse),
                       rr = as.numeric(cumulative$matRRfit),
                       low = as.numeric(cumulative$matRRlow),
                       high = as.numeric(cumulative$matRRhigh))
  }
  lag1_acf <- NA_real_
  daily_influence <- NULL
  if (model != "case_crossover") {
    r <- data.frame(county_fips = x$county_fips, date = x$date, pearson = residuals(fit, type = "pearson"))
    next_day <- transform(r, date = date + 1)
    pairs <- inner_join(r, next_day, by = c("county_fips", "date"))
    if (nrow(pairs) > 2L) lag1_acf <- cor(pairs$pearson.x, pairs$pearson.y)
    if (!site_results && model %in% c("ohca_count", "icu_offset", "all_icu_count")) {
      # Sum the contrast's estimating-function contributions within date,
      # preserving same-day dependence across counties and health systems.
      histories <- rbind(rep(high, diff(lag) + 1L), rep(ref, diff(lag) + 1L))
      contrast_cb <- crossbasis(histories, lag = lag, argvar = temp_basis, arglag = lag_basis)
      contrast_full <- setNames(numeric(length(coef(fit))), names(coef(fit)))
      contrast_full[cb_names] <- contrast_cb[1, ] - contrast_cb[2, ]
      stopifnot(isTRUE(all.equal(drop(contrast_full %*% coef(fit)), estimate, tolerance = 1e-8)))
      direction <- drop(summary(fit)$cov.unscaled %*% contrast_full)
      score <- drop(model.matrix(fit) %*% direction) * (x$y - fitted(fit))
      daily_influence <- aggregate(score ~ date, data = data.frame(date = x$date, score), FUN = sum)
    }
  }
  list(estimates = cbind(
    site = d$site_name[[1L]], source = d$source[[1L]], model, lag_min = lag[1], lag_max = lag[2],
    n_days = nrow(x), n_ohca = sum(x$ohca_admissions), n_icu = sum(x$n_icu_admissions),
    n_outcomes = sum(x$y), primary_contrast,
    dispersion = if (model == "case_crossover") NA_real_ else summary(fit)$dispersion,
    lag1_residual_correlation = lag1_acf, formula = paste(deparse(f), collapse = " ")
  ), coefficients = coef(reduced), covariance = vcov(reduced),
  reference_sensitivity = reference_sensitivity,
  partial_lags = partial, individual_lags = daily,
  temperature_support = if (model %in% c("ohca_count", "all_icu_count", "icu_offset")) {
    bins <- floor(temp + 0.5)
    data.frame(site = d$site_name[[1L]], temp_c = sort(unique(bins)),
               observations = as.integer(table(bins)))
  },
  county_day_temperatures = if (!site_results && model == "ohca_count") {
    count(tibble(site = d$site_name[[1L]], temp_c = temp), site, temp_c, name = "observations")
  },
  temp_range = temp_range, daily_influence = daily_influence)
}

fits <- list()
status <- list()
for (d in panels) {
  site <- d$site_name[[1L]]
  for (model in specs$model) {
    key <- paste(site, model, sep = ".")
    result <- tryCatch(fit_site(d, model), error = function(e) conditionMessage(e))
    if (is.character(result)) status[[key]] <- data.frame(site, model, status = result)
    else {
      fits[[key]] <- result
      status[[key]] <- data.frame(site, model, status = "ok")
    }
  }
}
summarize_aim1_coverage <- function(panels) {
  if (!length(panels)) return(tibble())
  bind_rows(panels) |>
    group_by(site_name, county_fips, source) |>
    summarise(start = min(date), end = max(date), calendar_days = n(), observed_days = sum(observed),
              inferred_zero_icu_days = sum(inferred_zero),
              confirmed_zero_icu_days = sum(confirmed_zero),
              incomplete_days = sum(site_status == "incomplete"),
              not_reporting_days = sum(site_status == "not_reporting"),
              inactive_days = sum(site_status == "inactive"),
              unknown_empty_days = sum(site_status == "unknown" & is.na(n_icu_admissions)),
              zero_ohca_days = sum(observed & ohca_admissions == 0),
              missing_tmax = sum(is.na(tmax_mean_c)), missing_rmax = sum(is.na(rmax_mean_pct)),
              missing_pm25 = sum(is.na(pm25_ug_m3)), n_ohca = sum(ohca_admissions, na.rm = TRUE),
              n_icu = sum(n_icu_admissions, na.rm = TRUE), .groups = "drop")
}

audit <- summarize_aim1_coverage(panels)
subgroup_outputs <- fit_aim1_subgroups(inputs, panels, temp_basis, hot, cold)
if (site_results) {
  result <- list(format_version = 1L, site = local_sites[[1L]], signature = signature,
                 fits = lapply(fits, function(fit) fit[fit_fields]), status = bind_rows(status),
                 subgroups = subgroup_outputs, coverage = audit,
                 software = c(R = as.character(getRversion()),
                              vapply(c("dplyr", "dlnm", "metafor", "fixest"), function(package) {
                                if (requireNamespace(package, quietly = TRUE))
                                  as.character(packageVersion(package)) else NA_character_
                              }, character(1))))
  dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
  saveRDS(result, out)
  message("Wrote Aim 1 site model results to ", out)
  quit(save = "no")
}

by_site_order <- function(x, site_column = "site") {
  if (!nrow(x)) return(x)
  x[order(match(x[[site_column]], sites_in_order)), , drop = FALSE]
}
for (result in returned) {
  fits <- c(fits, result$fits)
  subgroup_outputs <- Map(bind_rows, subgroup_outputs, result$subgroups)
}
fit_site_names <- vapply(fits, function(fit) fit$estimates$site, character(1))
fits <- fits[order(match(fit_site_names, sites_in_order))]
status_table <- by_site_order(bind_rows(bind_rows(status), bind_rows(lapply(returned, "[[", "status"))))
audit <- by_site_order(bind_rows(audit, bind_rows(lapply(returned, "[[", "coverage"))), "site_name")
subgroup_outputs <- lapply(subgroup_outputs, by_site_order)
est <- bind_rows(lapply(fits, "[[", "estimates"))
if (!nrow(est)) stop("No models estimable. ", paste(unique(status_table$status), collapse = "; "))
pool <- function(x) {
  model <- rma.uni(yi = log_rr, sei = se, data = x, method = "REML", test = "adhoc")
  data.frame(k = nrow(x), sites = paste(x$site, collapse = "+"), rr = exp(as.numeric(coef(model))),
             low = exp(model$ci.lb), high = exp(model$ci.ub), tau2 = model$tau2)
}
pooled <- list()
leaveout <- list()
pm_sites <- est |>
  filter(model %in% pm_models, supported) |>
  count(site, name = "n_models") |>
  filter(n_models == length(pm_models)) |>
  pull(site)
for (name in unique(est$model)) {
  eligible <- filter(est, model == name, supported)
  if (name %in% pm_models) eligible <- filter(eligible, site %in% pm_sites)
  verified <- filter(eligible, source != "archived_flagship_proxy")
  if (nrow(verified) >= 2L)
    pooled[[paste0(name, "_county")]] <- cbind(model = name, set = "county_linked", pool(verified))
  if (nrow(eligible) > nrow(verified) && nrow(eligible) >= 2L)
    pooled[[paste0(name, "_proxy")]] <- cbind(model = name, set = "including_flagship_proxy", pool(eligible))
  if (nrow(eligible) >= 3L && name %in% c("ohca_count", "icu_offset")) {
    for (site in eligible$site)
      leaveout[[paste(name, site)]] <- cbind(model = name, excluded = site, pool(filter(eligible, .data$site != .env$site)))
  }
}
pooled_estimates <- bind_rows(pooled)
subgroup_pooled <- pool_aim1_subgroups(subgroup_outputs$subgroup_site_estimates, pool)
reference_estimates <- bind_rows(lapply(fits, "[[", "reference_sensitivity"))
pooled_references <- data.frame()
if (nrow(reference_estimates)) {
  reference_eligible <- filter(reference_estimates, supported, source != "archived_flagship_proxy")
  matched_pm <- reference_eligible |>
    filter(model %in% pm_models) |>
    count(site, reference_c, hot_c, name = "n_models") |>
    filter(n_models == length(pm_models))
  pooled_references <- bind_rows(
    filter(reference_eligible, !model %in% pm_models),
    semi_join(filter(reference_eligible, model %in% pm_models), matched_pm,
              by = c("site", "reference_c", "hot_c"))
  ) |>
    group_by(model, lag_min, lag_max, reference_c, hot_c) |>
    group_modify(function(d, key) if (nrow(d) >= 2L) pool(d) else tibble()) |>
    ungroup()
}
partial_lags <- bind_rows(lapply(fits, "[[", "partial_lags"))
individual_lags <- bind_rows(lapply(fits, "[[", "individual_lags"))
pool_lags <- function(estimates, cumulative) {
  if (!nrow(estimates)) return(data.frame())
  estimates |>
    filter(supported, source != "archived_flagship_proxy",
           !model %in% pm_models | site %in% pm_sites) |>
    group_by(model, lag_max) |>
    group_modify(function(d, key) {
      if (nrow(d) < 2L) return(tibble())
      cbind(lag_min = if (cumulative) 0L else key$lag_max, pool(d))
    }) |>
    ungroup()
}
pooled_partial <- pool_lags(partial_lags, cumulative = TRUE)
pooled_individual <- pool_lags(individual_lags, cumulative = FALSE)
pm_estimates <- est |>
  filter(model %in% pm_models) |>
  transmute(model, site, set = "site", sites = site,
            reference_c, hot_c, n_days, n_ohca, supported, rr, low, high)
if (nrow(pooled_estimates)) {
  pm_pooled <- pooled_estimates |>
    filter(model %in% pm_models) |>
    mutate(site = "Pooled", reference_c = cold, hot_c = hot) |>
    select(model, site, set, sites, reference_c, hot_c, rr, low, high)
  pm_estimates <- bind_rows(pm_estimates, pm_pooled)
}
pm_summary <- pm_estimates |>
  mutate(adjustment = if_else(model == "pm25_adjusted", "adjusted", "unadjusted")) |>
  select(-model) |>
  tidyr::pivot_wider(names_from = adjustment, values_from = c(supported, rr, low, high),
                    names_glue = "{adjustment}_{.value}")
date_hac <- function(selected, model) {
  series <- lapply(selected, "[[", "daily_influence")
  dates <- do.call(c, lapply(series, "[[", "date"))
  calendar <- seq(min(dates), max(dates), by = "day")
  scores <- vapply(series, function(s) {
    values <- s$score[match(calendar, s$date)]
    replace(values, is.na(values), 0)
  }, numeric(length(calendar)))
  V <- crossprod(scores)
  bandwidth <- 14L
  for (lag in seq_len(bandwidth)) {
    prod <- crossprod(head(scores, -lag), tail(scores, -lag))
    V <- V + (1 - lag / (bandwidth + 1L)) * (prod + t(prod))
  }
  site_est <- bind_rows(lapply(selected, "[[", "estimates"))
  # Keep the inverse-variance weights of the working fixed-effect summary.
  w <- 1 / site_est$se^2
  w <- w / sum(w)
  beta <- sum(w * site_est$log_rr)
  se <- sqrt(drop(crossprod(w, V %*% w)))
  data.frame(model, sites = paste(site_est$site, collapse = "+"), bandwidth_days = bandwidth,
             rr = exp(beta), low = exp(beta - 1.96 * se), high = exp(beta + 1.96 * se))
}
hac <- list()
for (model_name in c("ohca_count", "icu_offset", "all_icu_count")) {
  selected <- Filter(function(x) x$estimates$model == model_name && x$estimates$supported &&
                       x$estimates$source != "archived_flagship_proxy" &&
                       !is.null(x$daily_influence), fits)
  if (length(selected) >= 2L) hac[[model_name]] <- date_hac(selected, model_name)
}

# Pool reduced cumulative coefficients using a parsimonious between-site covariance.
make_curve <- function(selected, set) {
  rows <- bind_rows(lapply(seq_along(selected), function(i) {
    b <- selected[[i]]$coefficients
    data.frame(site = selected[[i]]$estimates$site, component = factor(seq_along(b)), beta = b)
  }))
  V <- as.matrix(Matrix::bdiag(lapply(selected, "[[", "covariance")))
  m <- rma.mv(beta, V, mods = ~ component - 1, random = ~ component | site,
              struct = "ID", data = rows, method = "REML")
  ranges <- do.call(rbind, lapply(selected, "[[", "temp_range"))
  grid <- seq(ceiling(max(ranges[, 1])), floor(min(ranges[, 2])), by = 0.5)
  cbind(set, sites = paste(unique(rows$site), collapse = "+"),
        predict_curve(grid, coef(m), vcov(m)), tau2 = m$tau2)
}
predict_curve <- function(grid, beta, covariance) {
  b <- do.call(ns, c(list(x = grid), temp_basis[names(temp_basis) != "fun"]))
  contrasts <- sweep(b, 2, predict(b, cold)[1, ], "-")
  log_rr <- drop(contrasts %*% beta)
  se <- sqrt(rowSums((contrasts %*% covariance) * contrasts))
  data.frame(temp_c = grid, reference_c = cold, rr = exp(log_rr),
             low = exp(log_rr - 1.96 * se), high = exp(log_rr + 1.96 * se))
}
primary <- Filter(function(f) f$estimates$model == "ohca_count" && f$estimates$supported, fits)
county <- Filter(function(f) f$estimates$source != "archived_flagship_proxy", primary)
curves <- list()
if (length(county) >= 2L) curves$county <- make_curve(county, "county_linked")
if (length(primary) > length(county) && length(primary) >= 2L)
  curves$proxy <- make_curve(primary, "including_flagship_proxy")
count_fits <- Filter(function(f) f$estimates$model == "ohca_count", fits)
make_site_curves <- function(selected) bind_rows(lapply(selected, function(f) {
  grid <- seq(ceiling(f$temp_range[1] * 2) / 2, floor(f$temp_range[2] * 2) / 2, by = 0.5)
  cbind(site = f$estimates$site, source = f$estimates$source,
        predict_curve(grid, f$coefficients, f$covariance))
}))
site_curves <- make_site_curves(count_fits)
all_icu_fits <- Filter(function(f) f$estimates$model == "all_icu_count", fits)
all_icu_eligible <- Filter(function(f) f$estimates$supported &&
                            f$estimates$source != "archived_flagship_proxy", all_icu_fits)
all_icu_pooled <- if (length(all_icu_eligible) >= 2L)
  make_curve(all_icu_eligible, "county_linked") else data.frame()
offset_fits <- Filter(function(f) f$estimates$model == "icu_offset", fits)
offset_eligible <- Filter(function(f) f$estimates$supported &&
                           f$estimates$source != "archived_flagship_proxy", offset_fits)
offset_pooled <- if (length(offset_eligible) >= 2L)
  make_curve(offset_eligible, "county_linked") else data.frame()
coefficients <- bind_rows(lapply(fits, function(x) {
  b <- x$coefficients
  data.frame(site = x$estimates$site, model = x$estimates$model, term = seq_along(b), coefficient = b)
}))
covariances <- bind_rows(lapply(fits, function(x)
  cbind(site = x$estimates$site, model = x$estimates$model, as.data.frame(as.table(x$covariance)))))
dir.create(out, recursive = TRUE, showWarnings = FALSE)
temperature_distributions <- tibble(site = character(), temp_c = numeric(),
                                    observations = numeric(), population = character())
if (length(panels)) {
  local_count_fits <- Filter(function(fit) !is.null(fit$county_day_temperatures), count_fits)
  county_day_temperatures <- bind_rows(lapply(local_count_fits, "[[", "county_day_temperatures")) |>
    mutate(population = "county_days")
  admission_temperatures <- bind_rows(panels) |>
    filter(ohca_admissions > 0, is.finite(tmax_mean_c)) |>
    group_by(site = site_name, temp_c = tmax_mean_c) |>
    summarise(observations = sum(ohca_admissions), .groups = "drop") |>
    mutate(population = "ohca_admissions")
  temperature_distributions <- bind_rows(temperature_distributions, county_day_temperatures,
                                         admission_temperatures)
}
return_types <- data.frame(site = sites_in_order,
                           return_type = ifelse(sites_in_order %in% local_sites, "county_day", "model_results"))
outputs <- list(site_estimates = est, model_status = status_table, coverage = audit,
                site_return_types = return_types,
                pooled_estimates = pooled_estimates, pm25_sensitivity = pm_summary,
                site_reference_sensitivity = reference_estimates,
                pooled_reference_sensitivity = pooled_references,
                site_partial_lags = partial_lags, pooled_partial_lags = pooled_partial,
                site_individual_lags = individual_lags, pooled_individual_lags = pooled_individual,
                leave_one_site_out = bind_rows(leaveout),
                shared_date_sensitivity = bind_rows(hac),
                pooled_curve = bind_rows(curves), site_curves = site_curves,
                temperature_support = bind_rows(lapply(count_fits, "[[", "temperature_support")),
                temperature_distributions = temperature_distributions,
                all_icu_pooled_curve = all_icu_pooled, all_icu_site_curves = make_site_curves(all_icu_fits),
                all_icu_temperature_support = bind_rows(lapply(all_icu_fits, "[[", "temperature_support")),
                offset_pooled_curve = offset_pooled, offset_site_curves = make_site_curves(offset_fits),
                offset_temperature_support = bind_rows(lapply(offset_fits, "[[", "temperature_support")),
                reduced_coefficients = coefficients,
                reduced_covariances = covariances)
outputs <- c(outputs, subgroup_outputs, list(subgroup_pooled_estimates = subgroup_pooled))
for (name in names(outputs)) write.csv(outputs[[name]], file.path(out, paste0(name, ".csv")), row.names = FALSE)
sources <- c(paths, file.path(root, "reference/clif_hospital_geography.csv"),
             Sys.glob(file.path(root, "exposome", "daymet_county_*2018_2024*.parquet")),
             pm_files)
coverage_sources <- paste0(inputs, ".coverage.csv")
sources <- c(sources, coverage_sources[file.exists(coverage_sources)])
subgroup_sources <- paste0(inputs, ".subgroups.csv")
sources <- c(sources, subgroup_sources[file.exists(subgroup_sources)])
if (nzchar(historical_dir)) {
  historical_sources <- file.path(historical_dir, paste0(audit$site_name, "_ohca_icu_admission_rate_daily_timeseries.csv"))
  sources <- unique(c(sources, historical_sources[file.exists(historical_sources)]))
}
write.csv(data.frame(path = normalizePath(sources), md5 = unname(tools::md5sum(sources))),
          file.path(out, "input_manifest.csv"), row.names = FALSE)
writeLines(c(sprintf("Fixed temperature contrast: %g versus %g C", hot, cold),
             "Reference-temperature sensitivity: every integer from 15 through 25 C from the same fitted models",
             "Temperature interior knots: 0, 15, 25 C; boundary knots: -40, 45 C",
             "Lag spline interior knot: min lag + 0.4 * lag range; boundaries: lag endpoints",
             "Lag 0-1 and 0-2 refits: separate coefficients for each lag; partial lags: sums from the lag 0-5 fit",
             "PM2.5 sensitivity: same-day county mean, natural spline with 3 df; baseline uses identical county-days",
             "Scalar pooling: REML with modified Hartung-Knapp; assumes independent sites",
             "Curve pooling: REML with common component variance and zero cross-component covariance",
             capture.output(sessionInfo())), file.path(out, "specification.txt"))
print(filter(est, model %in% c("ohca_count", "icu_offset", "all_icu_count")) |>
        select(site, source, model, n_days, n_ohca, rr, low, high))
