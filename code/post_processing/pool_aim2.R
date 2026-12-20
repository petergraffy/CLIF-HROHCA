#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(dplyr)
  library(metafor)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L) stop("Usage: Rscript code/post_processing/pool_aim2.R OUTPUT_DIR SITE_DIR ...")
output_dir <- args[[1L]]
sites <- args[-1L]
read_sites <- function(file) {
  bind_rows(lapply(sites, function(site) readr::read_csv(file.path(site, file), show_col_types = FALSE)))
}
estimates <- read_sites("estimates.csv")
audit <- read_sites("coverage.csv")
status <- read_sites("model_status.csv")
stopifnot(!anyDuplicated(audit$site), !anyDuplicated(select(estimates, site, model, endpoint, reference_c, hot_c)))

pool_effect <- function(x, y, se, ratio) {
  x <- x[is.finite(x[[y]]) & is.finite(x[[se]]) & x[[se]] > 0, ]
  if (nrow(x) < 2L) return(tibble())
  fit <- metafor::rma.uni(yi = x[[y]], sei = x[[se]], method = "REML", test = "adhoc")
  transform_effect <- if (ratio) exp else identity
  tibble(k = nrow(x), sites = paste(x$site, collapse = "+"),
         n = sum(x$n), estimate = transform_effect(as.numeric(coef(fit))),
         low = transform_effect(fit$ci.lb), high = transform_effect(fit$ci.ub), tau2 = fit$tau2)
}
supported <- function(d) {
  filter(d, in_exposure_range, reference_support >= 10, hot_support >= 10)
}

pool_standard <- function(d, scenario = NULL) {
  groups <- c(scenario, "model", "endpoint", "reference_c", "hot_c")
  ratios <- d |>
    group_by(across(all_of(groups))) |>
    group_modify(function(d, key) pool_effect(d, "log_ratio", "se", ratio = TRUE)) |>
    ungroup() |>
    mutate(scale = if_else(model == "cause_specific_cox", "hazard ratio", "ratio of mean VFDs"))
  differences <- d |>
    filter(endpoint == "ventilator_free_days") |>
    group_by(across(all_of(groups))) |>
    group_modify(function(d, key) pool_effect(d, "difference_days", "difference_se", ratio = FALSE)) |>
    ungroup() |>
    mutate(scale = "difference in days")
  bind_rows(ratios, differences)
}

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
readr::write_csv(estimates, file.path(output_dir, "site_estimates.csv"))
readr::write_csv(audit, file.path(output_dir, "site_coverage.csv"))
readr::write_csv(status, file.path(output_dir, "site_model_status.csv"))
readr::write_csv(pool_standard(supported(estimates)), file.path(output_dir, "pooled_estimates.csv"))

covariate_files <- file.path(sites, "cox_covariate_estimates.csv")
covariate_files <- covariate_files[file.exists(covariate_files)]
if (length(covariate_files)) {
  covariate_types <- readr::cols(.default = readr::col_character(), n = readr::col_double(),
                                 log_ratio = readr::col_double(), se = readr::col_double())
  covariates <- bind_rows(lapply(covariate_files, readr::read_csv, col_types = covariate_types))
  stopifnot(all(covariates$site %in% audit$site),
            !anyDuplicated(select(covariates, site, endpoint, covariate, contrast)))
  model_keys <- c("site", "endpoint", "n", "method")
  primary_cox <- filter(estimates, model == "cause_specific_cox") |>
    distinct(across(all_of(model_keys)))
  if (nrow(anti_join(covariates, primary_cox, by = model_keys)))
    stop("Cox covariate estimates do not match the site, endpoint, cohort size, and method of the primary models.")
  pooled_covariates <- covariates |>
    filter(is.finite(log_ratio), is.finite(se), se > 0) |>
    group_by(endpoint, covariate, contrast) |>
    group_modify(function(data, key) {
      pooled <- pool_effect(data, "log_ratio", "se", ratio = TRUE)
      mutate(pooled, k_ridge = rep(sum(data$method == "ridge_demographic_nuisance"), nrow(pooled)))
    }) |>
    ungroup()
  readr::write_csv(pooled_covariates, file.path(output_dir, "pooled_cox_covariates.csv"))
}

pool_sensitivity <- function(prefix, label) {
  sensitivity_sites <- sites[file.exists(file.path(sites, paste0(prefix, "_coverage.csv")))]
  if (!length(sensitivity_sites)) return(invisible(NULL))
  read_sensitivity <- function(file) {
    bind_rows(lapply(sensitivity_sites, function(site)
      readr::read_csv(file.path(site, paste0(prefix, "_", file, ".csv")), show_col_types = FALSE)))
  }
  coverage <- read_sensitivity("coverage")
  if (prefix == "covid_era" && nrow(distinct(coverage, excluded_start, excluded_end)) != 1L)
    stop("COVID-era sensitivity returns use different exclusion windows.")
  readr::write_csv(coverage, file.path(output_dir, paste0("site_", prefix, "_coverage.csv")))
  readr::write_csv(read_sensitivity("model_status"),
                   file.path(output_dir, paste0("site_", prefix, "_model_status.csv")))
  sensitivity <- read_sensitivity("estimates")
  readr::write_csv(sensitivity, file.path(output_dir, paste0("site_", prefix, "_estimates.csv")))
  pooled_sensitivity <- tibble()
  if (nrow(sensitivity)) {
    keys <- c("site", "model", "endpoint", "reference_c", "hot_c")
    stopifnot(!anyDuplicated(select(sensitivity, all_of(keys))))
    paired <- bind_rows(setNames(list(estimates, sensitivity), c("full_period", label)), .id = "scenario") |>
      supported() |>
      filter(is.finite(log_ratio), is.finite(se), se > 0) |>
      group_by(across(all_of(keys))) |>
      filter(n_distinct(scenario) == 2L) |>
      mutate(across(any_of(c("difference_days", "difference_se")),
                    ~ if (all(is.finite(difference_days) & is.finite(difference_se) & difference_se > 0))
                      .x else NA_real_)) |>
      ungroup()
    pooled_sensitivity <- pool_standard(paired, "scenario")
  }
  readr::write_csv(pooled_sensitivity, file.path(output_dir, paste0("pooled_", prefix, ".csv")))
}

pool_sensitivity("covid_era", "exclude_covid_era")
pool_sensitivity("ed_pathway", "ed_pathway")

parameter_files <- file.path(sites, "temperature_parameters.csv")
parameters <- bind_rows(lapply(parameter_files[file.exists(parameter_files)], readr::read_csv,
                              show_col_types = FALSE))
if (nrow(parameters)) {
  basis <- paste0("temp_", 1:3)
  covariance_cols <- paste0("covariance_", basis)
  stopifnot(!anyDuplicated(select(parameters, site, endpoint, term)))
  omnibus <- function(d) {
    sites <- split(d, d$site)
    precisions <- lapply(sites, function(x) {
      x <- x[match(basis, x$term), ]
      covariance <- as.matrix(x[covariance_cols])
      if (!all(is.finite(covariance)) || !all(is.finite(x$coefficient))) return(NULL)
      precision <- tryCatch(chol2inv(chol(covariance)), error = function(e) NULL)
      if (is.null(precision)) return(NULL)
      list(precision = precision, weighted = precision %*% x$coefficient, n = x$n[1])
    })
    precisions <- Filter(Negate(is.null), precisions)
    if (length(precisions) < 2L) return(tibble())
    total <- Reduce(`+`, lapply(precisions, "[[", "precision"))
    weighted <- Reduce(`+`, lapply(precisions, "[[", "weighted"))
    wald <- drop(crossprod(weighted, solve(total, weighted)))
    tibble(k = length(precisions), sites = paste(names(precisions), collapse = "+"),
           n = sum(vapply(precisions, "[[", numeric(1), "n")), df = length(basis),
           wald, p = pchisq(wald, length(basis), lower.tail = FALSE),
           method = "common_effect_multivariate_wald")
  }
  readr::write_csv(parameters, file.path(output_dir, "site_temperature_parameters.csv"))
  readr::write_csv(group_modify(group_by(parameters, endpoint), function(d, key) omnibus(d)),
                   file.path(output_dir, "pooled_temperature_omnibus.csv"))
}

flow_files <- file.path(sites, "cohort_flow.csv")
if (any(file.exists(flow_files))) {
  readr::write_csv(bind_rows(lapply(flow_files[file.exists(flow_files)], readr::read_csv, show_col_types = FALSE)),
                   file.path(output_dir, "site_cohort_flow.csv"))
}

landmark_sites <- sites[file.exists(file.path(sites, "sofa_landmark_status.csv"))]
if (length(landmark_sites)) {
  read_landmark <- function(file) {
    bind_rows(lapply(landmark_sites, function(site)
      readr::read_csv(file.path(site, paste0("sofa_landmark_", file, ".csv")), show_col_types = FALSE)))
  }
  landmark <- read_landmark("estimates")
  for (file in c("coverage", "domains", "domain_counts", "status")) {
    readr::write_csv(read_landmark(file), file.path(output_dir, paste0("site_sofa_landmark_", file, ".csv")))
  }
  readr::write_csv(landmark, file.path(output_dir, "site_sofa_landmark_estimates.csv"))

  pool_landmark <- function(standard_error, effect, scale, ratio, vfd_only = FALSE) {
    eligible <- landmark |>
      supported() |>
      filter(is.finite(.data[[effect]]), is.finite(.data[[standard_error]]), .data[[standard_error]] > 0)
    if (vfd_only) eligible <- filter(eligible, endpoint == "ventilator_free_days")
    # Compare SOFA and non-SOFA estimates across the same sites per endpoint
    # and temperature contrast as well as the same patients within each site.
    eligible |>
      group_by(site, endpoint, reference_c, hot_c) |>
      filter(model == "landmark_all" |
               (all(c("landmark_matched", "landmark_sofa_24h") %in% model))) |>
      ungroup() |>
      group_by(model, endpoint, reference_c, hot_c) |>
      group_modify(function(d, key) pool_effect(d, effect, standard_error, ratio)) |>
      ungroup() |>
      mutate(scale = if_else(endpoint != "ventilator_free_days", "hazard ratio", scale))
  }
  pooled_landmark <- if (nrow(landmark)) {
    stopifnot(!anyDuplicated(select(landmark, site, model, endpoint, reference_c, hot_c)))
    bind_rows(pool_landmark("se", "log_ratio", "ratio of mean VFDs", ratio = TRUE),
              if ("difference_se" %in% names(landmark))
                pool_landmark("difference_se", "difference_days", "difference in days", ratio = FALSE, vfd_only = TRUE))
  } else tibble()
  readr::write_csv(pooled_landmark, file.path(output_dir, "pooled_sofa_landmark.csv"))
}

table1_sites <- sites[file.exists(file.path(sites, "table1_continuous_summary.csv"))]
if (length(table1_sites)) {
  read_table1 <- function(name) {
    data <- bind_rows(lapply(table1_sites, function(site)
      readr::read_csv(file.path(site, paste0("table1_", name, ".csv")), show_col_types = FALSE)))
    readr::write_csv(data, file.path(output_dir, paste0("site_table1_", name, ".csv")))
    data
  }
  has_discharge_outcomes <- file.exists(file.path(table1_sites, "table1_discharge_outcomes.csv"))
  if (any(has_discharge_outcomes) && !all(has_discharge_outcomes))
    stop("Table 1 returns use different export versions. Use matching site exports.")
  demographics <- read_table1("demographics")
  distributions <- read_table1("distributions")
  site_summary <- read_table1("continuous_summary")
  coverage <- distinct(site_summary, cohort, site, n_cohort) |>
    group_by(cohort) |>
    summarise(n_cohort = sum(n_cohort), k = n_distinct(site),
              sites = paste(sort(site), collapse = "+"), .groups = "drop")
  pool_table1_counts <- function(data, keys) {
    data |>
      group_by(across(all_of(keys))) |>
      summarise(n = sum(n), .groups = "drop") |>
      left_join(coverage, by = "cohort", relationship = "many-to-one") |>
      mutate(percent = if_else(n_cohort > 0, 100 * n / n_cohort, NA_real_))
  }
  pooled_demographics <- pool_table1_counts(demographics, c("cohort", "characteristic", "category"))
  if (all(has_discharge_outcomes)) {
    pooled_outcomes <- pool_table1_counts(read_table1("discharge_outcomes"), c("cohort", "category"))
    readr::write_csv(pooled_outcomes, file.path(output_dir, "pooled_table1_discharge_outcomes.csv"))
  }
  pooled_continuous <- distributions |>
    group_by(cohort, characteristic) |>
    group_modify(function(data, key) {
      present <- !is.na(data$value)
      values <- rep(data$value[present], data$n[present])
      quartiles <- if (length(values)) quantile(values, c(.25, .5, .75), names = FALSE) else rep(NA_real_, 3L)
      tibble(n_observed = length(values), n_missing = sum(data$n[!present]),
             q1 = quartiles[1L], median = quartiles[2L], q3 = quartiles[3L])
    }) |>
    ungroup() |>
    left_join(coverage, by = "cohort", relationship = "many-to-one")
  readr::write_csv(pooled_demographics, file.path(output_dir, "pooled_table1_demographics.csv"))
  readr::write_csv(pooled_continuous, file.path(output_dir, "pooled_table1_continuous_summary.csv"))
}
