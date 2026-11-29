#!/usr/bin/env Rscript

get_script_path <- function() {
  file_arg <- "--file="
  args <- commandArgs(trailingOnly = FALSE)
  match <- grep(file_arg, args, value = TRUE)
  if (length(match) == 0) {
    ofiles <- vapply(sys.frames(), function(frame) if (is.null(frame$ofile)) NA_character_ else frame$ofile, character(1))
    ofiles <- stats::na.omit(ofiles)
    if (length(ofiles) > 0) return(normalizePath(tail(ofiles, 1), winslash = "/", mustWork = TRUE))
    if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
      active_path <- rstudioapi::getActiveDocumentContext()$path
      if (nzchar(active_path)) return(normalizePath(active_path, winslash = "/", mustWork = TRUE))
    }
    stop("Could not determine script path. Run with Rscript or source the script from RStudio.")
  }
  normalizePath(sub(file_arg, "", match[[1]]), winslash = "/", mustWork = TRUE)
}

repo_root <- normalizePath(file.path(dirname(get_script_path()), ".."), winslash = "/", mustWork = TRUE)
source(file.path(repo_root, "code", "00_project_functions.R"))
ensure_user_library(repo_root)

suppressPackageStartupMessages({
  library(arrow)
  library(dplyr)
  library(lubridate)
  library(readr)
  library(stringr)
  library(tidyr)
})

START_DATE <- as_utc_datetime("2018-01-01")
END_DATE <- as_utc_datetime("2025-01-01")
ADULT_AGE_YEARS <- 18
OHCA_ICD10_PREFIXES <- c("I46")
OHCA_ICD9_PREFIXES <- c("4275")
MAX_HOURS_ADMISSION_TO_ICU <- 24
ALLOWED_OHCA_CARE_PATHWAYS <- c("icu", "ed -> icu", "ed -> procedural -> icu")

norm_code <- function(x) {
  x |>
    tidyr::replace_na("") |>
    as.character() |>
    stringr::str_to_upper() |>
    stringr::str_replace_all("[^A-Z0-9]", "") |>
    trimws()
}

infer_diagnosis_format <- function(dx_clean, diagnosis_code_format) {
  explicit <- diagnosis_code_format |>
    tidyr::replace_na("") |>
    as.character() |>
    stringr::str_to_upper()
  inferred <- ifelse(
    stringr::str_detect(dx_clean, "^[A-Z]"),
    "ICD10",
    ifelse(stringr::str_detect(dx_clean, "^[0-9]"), "ICD9", "")
  )
  ifelse(nchar(explicit) > 0, explicit, inferred)
}

derive_poa_flag <- function(df, diagnosis_source) {
  if ("poa_present" %in% names(df)) {
    raw <- df$poa_present
    numeric_flag <- suppressWarnings(as.integer(as.character(raw)))
    char_flag <- stringr::str_to_upper(as.character(raw))
    return(ifelse(!is.na(numeric_flag), numeric_flag == 1L, char_flag %in% c("Y", "YES", "TRUE", "T", "1")))
  }
  if (identical(diagnosis_source, "admission_diagnosis")) return(rep(TRUE, nrow(df)))
  rep(FALSE, nrow(df))
}

normalize_location_category <- function(x) {
  clean <- x |>
    tidyr::replace_na("Unknown") |>
    as.character() |>
    stringr::str_squish() |>
    stringr::str_to_lower()
  dplyr::na_if(clean, "")
}

collapse_pathway <- function(x) {
  x <- tidyr::replace_na(x, "unknown")
  if (length(x) == 0L) return("unknown")
  x <- x[c(TRUE, x[-1] != x[-length(x)])]
  paste(x, collapse = " -> ")
}

export_args <- commandArgs(trailingOnly = TRUE)
modes <- c("--hospital-id-preflight", "--aim1-export", "--aim2-export", "--aim2-aj-export")
if (length(export_args) != 2L || !export_args[[1L]] %in% modes || !nzchar(export_args[[2L]])) {
  stop("Usage: Rscript code/01_build_ohca_cohort.R {",
       paste(modes, collapse = " | "), "} OUTPUT_PATH", call. = FALSE)
}
mode <- export_args[[1L]]
export_path <- export_args[[2L]]
config <- load_project_config(repo_root)
config$site_name <- Sys.getenv("CLIF_SITE_NAME", unset = config$site_name)
validate_site_name(config, repo_root)
tables_path <- resolve_tables_path(config)
file_type <- resolve_file_type(config)
site_name <- config$site_name

hospitalization <- read_clif_table(tables_path, file_type, "hospitalization")
adt <- read_clif_table(tables_path, file_type, "adt")

hosp_source <- hospitalization |>
  transmute(
    patient_id = as.character(.data$patient_id),
    hospitalization_id = as.character(.data$hospitalization_id),
    admission_dttm = as_utc_datetime(.data$admission_dttm),
    discharge_dttm = as_utc_datetime(.data$discharge_dttm),
    age_at_admission = suppressWarnings(as.numeric(.data$age_at_admission)),
    discharge_category = if ("discharge_category" %in% names(hospitalization)) as.character(.data$discharge_category) else NA_character_,
    county_code = if ("county_code" %in% names(hospitalization)) as.character(.data$county_code) else NA_character_,
    state_code = if ("state_code" %in% names(hospitalization)) as.character(.data$state_code) else NA_character_
  )

hosp <- hosp_source |>
  mutate(
    county_fips = normalize_county_fips(.data$county_code),
    admission_date = as_clif_date(.data$admission_dttm)
  ) |>
  filter(
    !is.na(.data$admission_dttm),
    .data$admission_dttm >= START_DATE,
    .data$admission_dttm < END_DATE,
    .data$age_at_admission >= ADULT_AGE_YEARS
  )

adt_min <- adt |>
  transmute(
    hospitalization_id = as.character(.data$hospitalization_id),
    in_dttm = as_utc_datetime(.data$in_dttm),
    out_dttm = as_utc_datetime(.data$out_dttm),
    location_category = if ("location_category" %in% names(adt)) as.character(.data$location_category) else NA_character_,
    hospital_id = if ("hospital_id" %in% names(adt)) as.character(.data$hospital_id) else NA_character_
  )

icu_bounds <- adt_min |>
  filter(stringr::str_detect(stringr::str_to_lower(.data$location_category), "icu"), !is.na(.data$in_dttm)) |>
  group_by(.data$hospitalization_id) |>
  summarise(
    first_icu_in = min(.data$in_dttm, na.rm = TRUE),
    last_icu_out = if (all(is.na(.data$out_dttm))) max(.data$in_dttm, na.rm = TRUE) else max(.data$out_dttm, na.rm = TRUE),
    n_icu_segments = n(),
    .groups = "drop"
  ) |>
  mutate(icu_los_hours = as.numeric(difftime(.data$last_icu_out, .data$first_icu_in, units = "hours")))

all_icu <- hosp |>
  inner_join(icu_bounds, by = "hospitalization_id")

linkage <- first_icu_hospital_county(all_icu, adt_min, repo_root, config)
geography <- get_site_geography(repo_root, config)$geography
preflight_path <- switch(mode,
  "--hospital-id-preflight" = export_path,
  "--aim1-export" = paste0(export_path, ".hospital_linkage.csv"),
  file.path(export_path, "hospital_linkage.csv")
)
report_hospital_preflight(summarize_hospital_linkage(all_icu, linkage, geography, site_name),
                          preflight_path, site_name)
if (mode == "--hospital-id-preflight") quit(save = "no")

diagnosis_source <- NULL
for (candidate in c("hospital_diagnosis", "admission_diagnosis")) {
  if (file.exists(file.path(tables_path, sprintf("clif_%s.%s", candidate, file_type)))) {
    diagnosis_source <- candidate
    break
  }
}
if (is.null(diagnosis_source)) stop("Could not find clif_hospital_diagnosis or clif_admission_diagnosis.")
diagnosis <- read_clif_table(tables_path, file_type, diagnosis_source)

patient <- read_clif_table(tables_path, file_type, "patient")
patient_min <- patient |>
  mutate(patient_id = as.character(.data$patient_id))
for (col_name in c("sex_category", "race_category", "ethnicity_category")) {
  if (!col_name %in% names(patient_min)) patient_min[[col_name]] <- NA_character_
}
patient_min <- patient_min |>
  transmute(
    patient_id = .data$patient_id,
    sex_category = as.character(.data$sex_category),
    race_category = as.character(.data$race_category),
    ethnicity_category = as.character(.data$ethnicity_category)
  )

hospital_lookup <- build_hospital_id_lookup(adt_min)
all_icu <- all_icu |>
  left_join(hospital_lookup, by = "hospitalization_id") |>
  left_join(patient_min, by = "patient_id") |>
  mutate(hours_admission_to_icu = as.numeric(difftime(.data$first_icu_in, .data$admission_dttm, units = "hours"))) |>
  arrange(.data$admission_dttm, .data$hospitalization_id)

adt_pre_icu <- adt_min |>
  inner_join(all_icu |> select("hospitalization_id", "first_icu_in"), by = "hospitalization_id") |>
  filter(!is.na(.data$in_dttm), !is.na(.data$first_icu_in), .data$in_dttm <= .data$first_icu_in) |>
  arrange(.data$hospitalization_id, .data$in_dttm, .data$out_dttm) |>
  mutate(location_category_clean = normalize_location_category(.data$location_category))

care_pathways <- adt_pre_icu |>
  group_by(.data$hospitalization_id) |>
  summarise(
    care_pathway_to_icu = collapse_pathway(.data$location_category_clean),
    first_location_category = first(.data$location_category_clean),
    .groups = "drop"
  )

all_icu <- all_icu |>
  left_join(care_pathways, by = "hospitalization_id") |>
  mutate(
    care_pathway_to_icu = tidyr::replace_na(.data$care_pathway_to_icu, "unknown"),
    first_location_category = tidyr::replace_na(.data$first_location_category, "unknown"),
    allowed_ohca_care_pathway = .data$care_pathway_to_icu %in% ALLOWED_OHCA_CARE_PATHWAYS,
    icu_entry_within_24h = !is.na(.data$hours_admission_to_icu) &
      .data$hours_admission_to_icu < MAX_HOURS_ADMISSION_TO_ICU
  )

dx <- diagnosis |>
  transmute(
    hospitalization_id = as.character(.data$hospitalization_id),
    diagnosis_code = if ("diagnosis_code" %in% names(diagnosis)) as.character(.data$diagnosis_code) else NA_character_,
    diagnosis_code_format = if ("diagnosis_code_format" %in% names(diagnosis)) as.character(.data$diagnosis_code_format) else NA_character_
  ) |>
  mutate(
    diagnosis_code_clean = norm_code(.data$diagnosis_code),
    diagnosis_code_format = infer_diagnosis_format(.data$diagnosis_code_clean, .data$diagnosis_code_format),
    poa_flag = derive_poa_flag(diagnosis, diagnosis_source)
  )

dx_ohca <- dx |>
  filter(
    .data$poa_flag,
    (
      stringr::str_detect(.data$diagnosis_code_format, "10") &
        stringr::str_starts(.data$diagnosis_code_clean, OHCA_ICD10_PREFIXES)
    ) |
      (
        stringr::str_detect(.data$diagnosis_code_format, "9") &
          stringr::str_starts(.data$diagnosis_code_clean, OHCA_ICD9_PREFIXES)
      )
  ) |>
  group_by(.data$hospitalization_id) |>
  summarise(
    ohca_poa = 1L,
    ohca_codes = paste(sort(unique(.data$diagnosis_code_clean)), collapse = " | "),
    .groups = "drop"
  )

ohca_unrestricted <- all_icu |>
  inner_join(dx_ohca, by = "hospitalization_id") |>
  arrange(.data$admission_dttm, .data$hospitalization_id)

ohca <- ohca_unrestricted |>
  filter(.data$allowed_ohca_care_pathway, .data$icu_entry_within_24h)

if (mode == "--aim1-export") {
  source(file.path(repo_root, "code", "aim1_hospital_county_export.R"))
  export_aim1_counts(export_path, hosp_source, hosp, all_icu, ohca_unrestricted, ohca,
                     adt_min, linkage, hospitalization, diagnosis_source, repo_root, config,
                     as.Date(START_DATE), as.Date(END_DATE) - 1L)
  quit(save = "no")
}

readr::write_csv(summarize_hospital_linkage(all_icu, linkage, geography, site_name, ohca$hospitalization_id),
                 preflight_path)
ohca <- ohca |>
  select(-any_of("county_fips")) |>
  left_join(select(linkage, hospitalization_id, county_fips, fallback, ambiguous), by = "hospitalization_id")

source(file.path(repo_root, "code", "aim2_hospital_outcomes.R"))
if (mode == "--aim2-aj-export") {
  run_aim2_aj_site(export_path, ohca, patient, adt_min, repo_root, site_name)
  quit(save = "no")
}
source(file.path(repo_root, "code", "aim2_table1.R"))
source(file.path(repo_root, "code", "aim2_sofa_landmark.R"))
source(file.path(repo_root, "code", "aim2_cif_uncertainty.R"))
run_aim2_site(export_path, ohca, hosp_source, patient, diagnosis, adt_min,
              diagnosis_source, tables_path, file_type, repo_root, site_name)
