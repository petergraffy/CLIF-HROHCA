#!/usr/bin/env Rscript

get_script_path <- function() {
  file_arg <- "--file="
  args <- commandArgs(trailingOnly = FALSE)
  match <- grep(file_arg, args, value = TRUE)
  if (length(match) == 0) {
    ofiles <- vapply(sys.frames(), function(frame) if (is.null(frame$ofile)) NA_character_ else frame$ofile, character(1))
    ofiles <- stats::na.omit(ofiles)
    if (length(ofiles) > 0) return(normalizePath(tail(ofiles, 1), winslash = "/", mustWork = TRUE))
    stop("Could not determine script path. Run with Rscript.")
  }
  normalizePath(sub(file_arg, "", match[[1]]), winslash = "/", mustWork = TRUE)
}

repo_root <- normalizePath(file.path(dirname(get_script_path()), "..", ".."), winslash = "/", mustWork = TRUE)
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(stringr)
  library(tidyr)
})

site_name <- "JHU"
export_dir <- file.path(repo_root, "output", "final", "federated_exports")
diagnostic_dir <- file.path(repo_root, "output", "final", "federated_pooled", "diagnostics")
dir.create(diagnostic_dir, recursive = TRUE, showWarnings = FALSE)

default_audit_path <- "/Users/saborpete/Library/CloudStorage/Box-Box/CLIF/Projects/CLIF-Heat-Related-OHCA/JHU/final 06-26/ohca_icu_phenotypes/ohca_icu_72h_phenotype_patient_audit.csv"
audit_path <- Sys.getenv("JHU_72H_PATIENT_AUDIT_PATH", unset = default_audit_path)
if (!file.exists(audit_path)) {
  stop("Missing JHU 72h phenotype patient audit: ", audit_path, call. = FALSE)
}

safe_pct <- function(n, denom) ifelse(denom > 0, 100 * n / denom, NA_real_)
yes <- function(x) {
  if (is.logical(x)) return(replace_na(x, FALSE))
  if (is.numeric(x)) return(replace_na(x != 0, FALSE))
  replace_na(tolower(as.character(x)) %in% c("true", "t", "yes", "y", "1"), FALSE)
}
safe_chr <- function(x) {
  x <- as.character(x)
  x[is.na(x) | !nzchar(x)] <- "Missing"
  x
}
finite_numeric <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  x[is.finite(x)]
}
fmt_n <- function(n) format(round(n), big.mark = ",", scientific = FALSE)
fmt_n_pct <- function(n, denom) {
  if (!is.finite(denom) || denom <= 0) return(NA_character_)
  sprintf("%s (%.1f%%)", fmt_n(n), 100 * n / denom)
}
fmt_median_iqr <- function(x) {
  x <- finite_numeric(x)
  if (length(x) == 0L) return(NA_character_)
  q <- stats::quantile(x, probs = c(0.25, 0.5, 0.75), na.rm = TRUE, names = FALSE)
  sprintf("%.1f [%.1f, %.1f]", q[[2]], q[[1]], q[[3]])
}
fmt_median_iqr_n <- function(x) {
  x <- finite_numeric(x)
  if (length(x) == 0L) return(NA_character_)
  sprintf("%s; n=%s", fmt_median_iqr(x), fmt_n(length(x)))
}

read_export <- function(suffix) {
  path <- file.path(export_dir, paste0(site_name, "_", suffix, ".csv"))
  if (!file.exists(path)) return(tibble())
  readr::read_csv(path, show_col_types = FALSE)
}

write_export <- function(dat, suffix) {
  path <- file.path(export_dir, paste0(site_name, "_", suffix, ".csv"))
  readr::write_csv(dat, path)
  invisible(path)
}

parse_count <- function(x) {
  out <- suppressWarnings(as.numeric(stringr::str_replace_all(stringr::str_extract(as.character(x), "^[0-9,]+"), ",", "")))
  out[is.na(out)] <- 0
  out
}

allocate_counts <- function(total, weights) {
  weights <- as.numeric(weights)
  weights[!is.finite(weights) | weights < 0] <- 0
  if (total <= 0 || sum(weights) <= 0) return(rep(0L, length(weights)))
  raw <- total * weights / sum(weights)
  base <- floor(raw)
  remainder <- total - sum(base)
  if (remainder > 0) {
    order_idx <- order(raw - base, decreasing = TRUE)
    base[order_idx[seq_len(remainder)]] <- base[order_idx[seq_len(remainder)]] + 1
  }
  as.integer(base)
}

add_table2_continuous <- function(df, section, characteristic, variable, phenotype_levels) {
  if (!variable %in% names(df)) return(tibble())
  vals <- vapply(phenotype_levels, function(ph) fmt_median_iqr(df[[variable]][df$phenotype == ph]), character(1))
  tibble(section = section, characteristic = characteristic, level = "") |>
    bind_cols(as_tibble(as.list(vals)))
}

add_table2_binary <- function(df, section, characteristic, variable, phenotype_levels) {
  if (!variable %in% names(df)) return(tibble())
  vals <- vapply(phenotype_levels, function(ph) {
    sub <- yes(df[[variable]][df$phenotype == ph])
    fmt_n_pct(sum(sub, na.rm = TRUE), length(sub))
  }, character(1))
  tibble(section = section, characteristic = characteristic, level = "Yes") |>
    bind_cols(as_tibble(as.list(vals)))
}

add_table2_categorical <- function(df, section, characteristic, variable, phenotype_levels) {
  if (!variable %in% names(df)) return(tibble())
  levels_all <- names(sort(table(safe_chr(df[[variable]])), decreasing = TRUE))
  rows <- lapply(levels_all, function(lvl) {
    vals <- vapply(phenotype_levels, function(ph) {
      sub <- safe_chr(df[[variable]][df$phenotype == ph])
      fmt_n_pct(sum(sub == lvl, na.rm = TRUE), length(sub))
    }, character(1))
    tibble(section = section, characteristic = characteristic, level = lvl) |>
      bind_cols(as_tibble(as.list(vals)))
  })
  bind_rows(rows)
}

add_table1_continuous <- function(df, section, characteristic, variable) {
  if (!variable %in% names(df)) return(tibble())
  tibble(section = section, characteristic = characteristic, level = "", value = fmt_median_iqr(df[[variable]]))
}

add_table1_binary <- function(df, section, characteristic, variable) {
  if (!variable %in% names(df)) return(tibble())
  sub <- yes(df[[variable]])
  tibble(section = section, characteristic = characteristic, level = "Yes", value = fmt_n_pct(sum(sub, na.rm = TRUE), length(sub)))
}

add_table1_categorical <- function(df, section, characteristic, variable) {
  if (!variable %in% names(df)) return(tibble())
  levels_all <- names(sort(table(safe_chr(df[[variable]])), decreasing = TRUE))
  rows <- lapply(levels_all, function(lvl) {
    sub <- safe_chr(df[[variable]])
    tibble(section = section, characteristic = characteristic, level = lvl, value = fmt_n_pct(sum(sub == lvl, na.rm = TRUE), length(sub)))
  })
  bind_rows(rows)
}

scale_exported_count_rows <- function(existing, corrected_denoms, sections) {
  demo_rows <- existing |>
    filter(.data$section %in% sections)
  if (nrow(demo_rows) == 0) return(demo_rows)

  for (ph in names(corrected_denoms)) {
    row_groups <- demo_rows |>
      group_by(.data$section, .data$characteristic) |>
      group_split()

    scaled_groups <- lapply(row_groups, function(group_dat) {
      if (all(is.na(group_dat$level) | !nzchar(as.character(group_dat$level)))) return(group_dat)
      weights <- parse_count(group_dat[[ph]])
      new_counts <- allocate_counts(corrected_denoms[[ph]], weights)
      group_dat[[ph]] <- vapply(new_counts, fmt_n_pct, character(1), denom = corrected_denoms[[ph]])
      group_dat
    })
    demo_rows <- bind_rows(scaled_groups)
  }
  demo_rows
}

scale_exported_table1_count_rows <- function(existing, corrected_denom, sections) {
  out <- existing |>
    filter(.data$section %in% sections)
  if (nrow(out) == 0) return(out)

  row_groups <- out |>
    group_by(.data$section, .data$characteristic) |>
    group_split()

  scaled_groups <- lapply(row_groups, function(group_dat) {
    if (all(is.na(group_dat$level) | !nzchar(as.character(group_dat$level)))) return(group_dat)
    weights <- parse_count(group_dat$value)
    new_counts <- allocate_counts(corrected_denom, weights)
    group_dat$value <- vapply(new_counts, fmt_n_pct, character(1), denom = corrected_denom)
    group_dat
  })

  bind_rows(scaled_groups)
}

audit_raw <- readr::read_csv(audit_path, show_col_types = FALSE)
audit <- audit_raw |>
  mutate(
    hospitalization_id = as.character(.data$hospitalization_id),
    admission_date = as.Date(.data$admission_date),
    tmax_mean_c = suppressWarnings(as.numeric(.data$tmax_mean_c)),
    rmax_mean_pct = suppressWarnings(as.numeric(.data$rmax_mean_pct))
  ) |>
  arrange(.data$hospitalization_id, .data$admission_date) |>
  distinct(.data$hospitalization_id, .keep_all = TRUE)

phenotype_levels <- c(
  "alive_no_imv",
  "regained_consciousness_extubated",
  "limited_brain_function",
  "anoxic_brain_injury",
  "unclassified"
)
primary_levels <- setdiff(phenotype_levels, "unclassified")
corrected_denoms <- vapply(phenotype_levels, function(ph) sum(audit$phenotype == ph, na.rm = TRUE), numeric(1))

correction_summary <- tibble(
  site_name = site_name,
  audit_path = audit_path,
  raw_rows = nrow(audit_raw),
  deduplicated_hospitalizations = nrow(audit),
  removed_duplicate_rows = nrow(audit_raw) - nrow(audit)
)
readr::write_csv(correction_summary, file.path(diagnostic_dir, "jhu_72h_dedup_correction_summary.csv"))

phenotype_summary <- audit |>
  mutate(phenotype = factor(.data$phenotype, levels = phenotype_levels)) |>
  count(.data$phenotype, name = "n", .drop = FALSE) |>
  mutate(
    phenotype = as.character(.data$phenotype),
    pct = safe_pct(.data$n, sum(.data$n)),
    site_name = site_name,
    .before = 1
  ) |>
  select("site_name", "pct", "phenotype", "n")
write_export(phenotype_summary, "ohca_icu_72h_phenotype_summary")

consort <- read_export("ohca_icu_72h_consort_flow")
if (nrow(consort) > 0) {
  count_for <- function(level) sum(audit$phenotype == level, na.rm = TRUE)
  replacements <- tibble(
    step_order = c(4, 5, 6, 7, 8, 9),
    corrected_n = c(
      nrow(audit),
      sum(audit$phenotype %in% primary_levels, na.rm = TRUE),
      count_for("alive_no_imv"),
      count_for("regained_consciousness_extubated"),
      count_for("limited_brain_function"),
      count_for("anoxic_brain_injury")
    )
  )
  consort <- consort |>
    select(-any_of("corrected_n")) |>
    left_join(replacements, by = "step_order") |>
    mutate(
      n = ifelse(!is.na(.data$corrected_n), .data$corrected_n, .data$n),
      n_excluded_since_previous = dplyr::lag(.data$n) - .data$n,
      n_excluded_since_previous = ifelse(.data$step_order == 1L | .data$step_order >= 6L, NA_real_, .data$n_excluded_since_previous)
    ) |>
    select(-"corrected_n")
  write_export(consort, "ohca_icu_72h_consort_flow")
}

evidence_summary <- audit |>
  group_by(.data$phenotype) |>
  summarise(
    n = n(),
    anoxic_dx_pct = safe_pct(sum(yes(.data$anoxic_brain_injury_dx)), n()),
    brain_death_dx_pct = safe_pct(sum(yes(.data$brain_death_dx)), n()),
    severe_neuro_signal_pct = safe_pct(sum(yes(.data$severe_neuro_signal)), n()),
    awake_signal_pct = safe_pct(sum(yes(.data$awake_signal)), n()),
    impaired_neuro_signal_pct = safe_pct(sum(yes(.data$impaired_neuro_signal)), n()),
    extubated_by_72h_pct = safe_pct(sum(yes(.data$extubated_by_72h)), n()),
    imv_48_72h_pct = safe_pct(sum(yes(.data$any_imv_48_72h)), n()),
    hospital_death_pct = safe_pct(sum(suppressWarnings(as.numeric(.data$hospital_death)) == 1, na.rm = TRUE), n()),
    median_tmax_c = median(.data$tmax_mean_c, na.rm = TRUE),
    median_rmax_pct = median(.data$rmax_mean_pct, na.rm = TRUE),
    .groups = "drop"
  ) |>
  mutate(site_name = site_name, .before = 1)
write_export(evidence_summary, "ohca_icu_72h_phenotype_evidence_summary")

mechanism_summary <- audit |>
  mutate(
    ohca_mechanism = tidyr::replace_na(.data$ohca_mechanism, "unclear_other"),
    phenotype = factor(.data$phenotype, levels = phenotype_levels)
  ) |>
  count(.data$ohca_mechanism, .data$phenotype, name = "n", .drop = FALSE) |>
  group_by(.data$ohca_mechanism) |>
  mutate(pct_within_mechanism = safe_pct(.data$n, sum(.data$n))) |>
  ungroup() |>
  group_by(.data$phenotype) |>
  mutate(pct_within_phenotype = safe_pct(.data$n, sum(.data$n))) |>
  ungroup() |>
  mutate(site_name = site_name, phenotype = as.character(.data$phenotype), .before = 1)
write_export(mechanism_summary, "ohca_icu_72h_ohca_mechanism_summary")

temperature_values <- audit$tmax_mean_c[is.finite(audit$tmax_mean_c)]
temperature_distribution_summary <- tibble(
  site_name = site_name,
  n = length(temperature_values),
  mean_tmax_c = mean(temperature_values, na.rm = TRUE),
  sd_tmax_c = stats::sd(temperature_values, na.rm = TRUE),
  median_tmax_c = stats::median(temperature_values, na.rm = TRUE),
  q1_tmax_c = stats::quantile(temperature_values, 0.25, na.rm = TRUE, names = FALSE),
  q3_tmax_c = stats::quantile(temperature_values, 0.75, na.rm = TRUE, names = FALSE),
  min_tmax_c = min(temperature_values, na.rm = TRUE),
  max_tmax_c = max(temperature_values, na.rm = TRUE)
)
write_export(temperature_distribution_summary, "ohca_icu_72h_admission_temperature_distribution_summary")

if (length(temperature_values) >= 2 && length(unique(temperature_values)) >= 2) {
  density_fit <- stats::density(
    temperature_values,
    from = floor(min(temperature_values, na.rm = TRUE) - 5),
    to = ceiling(max(temperature_values, na.rm = TRUE) + 5),
    n = 512
  )
  temperature_density <- tibble(
    site_name = site_name,
    tmax_mean_c = density_fit$x,
    density = density_fit$y,
    n = length(temperature_values),
    median_tmax_c = stats::median(temperature_values, na.rm = TRUE),
    q1_tmax_c = stats::quantile(temperature_values, 0.25, na.rm = TRUE, names = FALSE),
    q3_tmax_c = stats::quantile(temperature_values, 0.75, na.rm = TRUE, names = FALSE)
  )
  write_export(temperature_density, "ohca_icu_72h_admission_temperature_density")
}

table1_existing <- read_export("ohca_icu_72h_table1")
if (nrow(table1_existing) > 0) {
  table1_existing <- table1_existing |>
    mutate(across(any_of(c("value", "level")), as.character))

  table1_demographics <- scale_exported_table1_count_rows(
    table1_existing,
    corrected_denom = nrow(audit),
    sections = c("Demographics")
  )

  table1 <- bind_rows(
    tibble(section = "Cohort", characteristic = "Four primary phenotype cohort", level = "", value = fmt_n(nrow(audit))),
    table1_demographics,
    add_table1_continuous(audit, "Admission exposure", "Admission-day Tmax, C, median [IQR]", "tmax_mean_c"),
    add_table1_continuous(audit, "Admission exposure", "Admission-day relative humidity, %, median [IQR]", "rmax_mean_pct"),
    add_table1_categorical(audit, "OHCA mechanism", "POA diagnosis mechanism", "ohca_mechanism"),
    add_table1_binary(audit, "Organ support", "Any IMV in first 72h", "any_imv_0_72h"),
    add_table1_binary(audit, "Organ support", "Any vasopressor in first 72h", "vaso_any_0_72h"),
    add_table1_binary(audit, "Organ support", "IMV evidence at ICU hours 48-72", "any_imv_48_72h"),
    add_table1_categorical(audit |> mutate(phenotype_label = dplyr::recode(
      .data$phenotype,
      alive_no_imv = "Alive/no IMV",
      regained_consciousness_extubated = "Regained consciousness/extubated",
      limited_brain_function = "Limited brain function",
      anoxic_brain_injury = "Anoxic brain injury",
      unclassified = "Unclassified",
      .default = .data$phenotype
    )), "72h phenotype", "Assigned phenotype", "phenotype_label"),
    add_table1_binary(audit, "Outcome", "Death within 72h", "death_within_72h"),
    add_table1_binary(audit, "Outcome", "In-hospital mortality", "hospital_death"),
    add_table1_binary(audit, "Discharge outcomes", "Alive discharge SNF", "discharge_alive_snf"),
    add_table1_binary(audit, "Discharge outcomes", "Alive discharge home", "discharge_alive_home"),
    add_table1_binary(audit, "Discharge outcomes", "Any tracheostomy evidence", "any_trach"),
    add_table1_binary(audit, "Discharge outcomes", "Discharge death/hospice", "discharge_death_hospice"),
    add_table1_binary(audit, "Discharge outcomes", "LTACH discharge with tracheostomy", "discharge_ltach_trach")
  ) |>
    mutate(site_name = .env$site_name, .before = 1)

  write_export(table1, "ohca_icu_72h_table1")
}

table2_existing <- read_export("ohca_icu_72h_table2_by_phenotype")
if (nrow(table2_existing) > 0) {
  table2_existing <- table2_existing |>
    mutate(across(any_of(phenotype_levels), as.character))

  table2_demographics <- scale_exported_count_rows(
    table2_existing,
    corrected_denoms,
    sections = c("Demographics")
  )

  gcs_rows <- table2_existing |>
    filter(.data$section == "Neurologic status")

  for (ph in names(corrected_denoms)) {
    gcs_rows[[ph]] <- ifelse(
      is.na(gcs_rows[[ph]]),
      NA_character_,
      stringr::str_replace(
        as.character(gcs_rows[[ph]]),
        "; n=[0-9,]+$",
        paste0("; n=", fmt_n(corrected_denoms[[ph]]))
      )
    )
  }

  table2 <- bind_rows(
    tibble(section = "Cohort", characteristic = "Phenotype cohort size", level = "") |>
      bind_cols(as_tibble(as.list(setNames(vapply(phenotype_levels, function(ph) fmt_n(corrected_denoms[[ph]]), character(1)), phenotype_levels)))),
    table2_demographics,
    add_table2_continuous(audit, "Admission exposure", "Admission-day Tmax, C, median [IQR]", "tmax_mean_c", phenotype_levels),
    add_table2_continuous(audit, "Admission exposure", "Admission-day relative humidity, %, median [IQR]", "rmax_mean_pct", phenotype_levels),
    add_table2_categorical(audit, "OHCA mechanism", "POA diagnosis mechanism", "ohca_mechanism", phenotype_levels),
    add_table2_binary(audit, "Organ support", "Any IMV in first 72h", "any_imv_0_72h", phenotype_levels),
    add_table2_binary(audit, "Organ support", "Any vasopressor in first 72h", "vaso_any_0_72h", phenotype_levels),
    add_table2_binary(audit, "Organ support", "IMV evidence at ICU hours 48-72", "any_imv_48_72h", phenotype_levels),
    add_table2_continuous(audit, "Organ dysfunction", "SOFA total at 24h, median [IQR]", "sofa_total_24h", phenotype_levels),
    add_table2_continuous(audit, "Organ dysfunction", "SOFA total at 48h, median [IQR]", "sofa_total_48h", phenotype_levels),
    add_table2_continuous(audit, "Organ dysfunction", "SOFA total at 72h, median [IQR]", "sofa_total_72h", phenotype_levels),
    add_table2_binary(audit, "72h phenotype evidence", "Extubated/no ongoing IMV by 72h", "extubated_by_72h", phenotype_levels),
    add_table2_binary(audit, "72h phenotype evidence", "Composite awake signal", "awake_signal", phenotype_levels),
    add_table2_binary(audit, "Awake signal components", "GCS total >=13 after ICU hour 12", "awake_gcs_total_ge13_24_72h", phenotype_levels),
    add_table2_binary(audit, "Awake signal components", "GCS motor = 6 after ICU hour 12", "awake_gcs_motor_6_24_72h", phenotype_levels),
    add_table2_binary(audit, "Awake signal components", "RASS >= -1 after ICU hour 12", "awake_rass_ge_minus1_24_72h", phenotype_levels),
    add_table2_binary(audit, "Awake signal components", "AVPU alert in first 72h", "any_avpu_alert_0_72h", phenotype_levels),
    add_table2_binary(audit, "Awake signal components", "SAT pass in first 72h", "sat_pass_0_72h", phenotype_levels),
    add_table2_binary(audit, "Awake signal components", "SBT pass in first 72h", "sbt_pass_0_72h", phenotype_levels),
    add_table2_binary(audit, "72h phenotype evidence", "Impaired neurologic signal", "impaired_neuro_signal", phenotype_levels),
    gcs_rows,
    add_table2_binary(audit, "Outcome", "In-hospital mortality", "hospital_death", phenotype_levels),
    add_table2_binary(audit, "Outcome", "Death within 72h", "death_within_72h", phenotype_levels),
    add_table2_binary(audit, "Discharge outcomes", "Discharge death/hospice", "discharge_death_hospice", phenotype_levels),
    add_table2_binary(audit, "Discharge outcomes", "LTACH discharge with tracheostomy", "discharge_ltach_trach", phenotype_levels),
    add_table2_binary(audit, "Discharge outcomes", "Any tracheostomy evidence", "any_trach", phenotype_levels),
    add_table2_binary(audit, "Discharge outcomes", "Alive discharge SNF", "discharge_alive_snf", phenotype_levels),
    add_table2_binary(audit, "Discharge outcomes", "Alive discharge home", "discharge_alive_home", phenotype_levels),
    add_table2_categorical(audit |> filter(.data$phenotype == "unclassified"), "Unclassified audit", "Reason unclassified", "unclassified_reason", phenotype_levels)
  ) |>
    mutate(site_name = .env$site_name, .before = 1)

  write_export(table2, "ohca_icu_72h_table2_by_phenotype")
}

message(
  "Wrote corrected aggregate JHU 72h count/density exports after removing ",
  format(correction_summary$removed_duplicate_rows, big.mark = ","),
  " duplicate rows."
)
