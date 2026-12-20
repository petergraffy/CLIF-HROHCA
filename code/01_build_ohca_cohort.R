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
modes <- c("--site-export", "--hospital-id-preflight", "--aim1-export", "--aim2-export", "--aim2-aj-export",
           "--aim2-cox-export")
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

preflight_only <- mode == "--hospital-id-preflight"
export_aim1 <- mode %in% c("--site-export", "--aim1-export")
export_aim2 <- mode %in% c("--site-export", "--aim2-export", "--aim2-aj-export", "--aim2-cox-export")
aim1_path <- if (mode == "--site-export")
  file.path(export_path, "aim1", paste0(site_name, "_county_day.csv")) else export_path
aim2_dir <- if (mode == "--site-export") file.path(export_path, "aim2") else export_path

hospitalization <- read_clif_table(
  tables_path, file_type, "hospitalization",
  required_columns = c("hospitalization_id", "admission_dttm", "age_at_admission",
                       if (!preflight_only) "patient_id", if (export_aim2) "discharge_dttm"),
  columns = if (!preflight_only) "discharge_category",
  optional_columns = if (export_aim1) "admission_type_category"
)
adt_min <- read_clif_table(
  tables_path, file_type, "adt",
  required_columns = c("hospitalization_id", "in_dttm", if (!preflight_only) "out_dttm"),
  columns = c("location_category", "hospital_id")
) |>
  mutate(across(c(hospitalization_id, location_category, hospital_id), as.character),
         across(any_of(c("in_dttm", "out_dttm")), as_utc_datetime))

hosp_source <- hospitalization |>
  mutate(across(any_of(c("patient_id", "hospitalization_id", "discharge_category")), as.character),
         across(any_of(c("admission_dttm", "discharge_dttm")), as_utc_datetime),
         age_at_admission = suppressWarnings(as.numeric(age_at_admission)))

icu_bounds <- adt_min |>
  filter(stringr::str_detect(stringr::str_to_lower(.data$location_category), "icu"), !is.na(.data$in_dttm)) |>
  group_by(.data$hospitalization_id) |>
  summarise(
    first_icu_in = min(.data$in_dttm, na.rm = TRUE),
    n_icu_segments = n(),
    .groups = "drop"
  )

# Apply the timing correction before study-window and exposure-date alignment.
first_icu <- icu_bounds$first_icu_in[match(hosp_source$hospitalization_id, icu_bounds$hospitalization_id)]
corrected <- !is.na(first_icu) & !is.na(hosp_source$admission_dttm) & first_icu < hosp_source$admission_dttm
hosp_source$admission_time_corrected <- corrected
hosp_source$admission_dttm[corrected] <- first_icu[corrected]

hosp <- hosp_source |>
  mutate(admission_date = as_clif_date(.data$admission_dttm)) |>
  filter(
    !is.na(.data$admission_dttm),
    .data$admission_dttm >= START_DATE,
    .data$admission_dttm < END_DATE,
    .data$age_at_admission >= ADULT_AGE_YEARS
  )

all_icu <- hosp |>
  inner_join(icu_bounds, by = "hospitalization_id")

linkage <- first_icu_hospital_county(all_icu, adt_min, repo_root, config)
geography <- get_site_geography(repo_root, config)$geography
aim2_linkage_path <- file.path(aim2_dir, "hospital_linkage.csv")
preflight_path <- if (preflight_only) export_path else if (export_aim1)
  paste0(aim1_path, ".hospital_linkage.csv") else aim2_linkage_path
report_hospital_preflight(summarize_hospital_linkage(all_icu, linkage, geography, site_name),
                          preflight_path, site_name)
if (preflight_only) quit(save = "no")
if (nrow(linkage) > 0L && all(is.na(linkage$county_fips))) {
  stop("Hospital ID preflight [", site_name, "]: no ICU admissions could be assigned a county. ",
       "Review hospital_linkage_status in ", preflight_path, ". ",
       "Confirm the first ICU hospital IDs in clif_adt and see config/README.md for local aliases.",
       call. = FALSE)
}

diagnosis_source <- NULL
for (candidate in c("hospital_diagnosis", "admission_diagnosis")) {
  if (file.exists(file.path(tables_path, sprintf("clif_%s.%s", candidate, file_type)))) {
    diagnosis_source <- candidate
    break
  }
}
if (is.null(diagnosis_source)) stop("Could not find clif_hospital_diagnosis or clif_admission_diagnosis.")
diagnosis <- read_clif_table(
  tables_path, file_type, diagnosis_source,
  required_columns = c("hospitalization_id", "diagnosis_code"),
  columns = "diagnosis_code_format", optional_columns = "poa_present"
)

demographic_columns <- if (mode != "--aim2-aj-export")
  c("sex_category", "race_category", "ethnicity_category") else character()
patient <- read_clif_table(
  tables_path, file_type, "patient", required_columns = "patient_id",
  columns = demographic_columns, optional_columns = if (export_aim2) "death_dttm"
)
if (length(demographic_columns)) {
  patient_min <- patient |>
    select(patient_id, all_of(demographic_columns)) |>
    mutate(across(everything(), as.character))
  all_icu <- left_join(all_icu, patient_min, by = "patient_id")
}
all_icu <- all_icu |>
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
    .groups = "drop"
  )

all_icu <- all_icu |>
  left_join(care_pathways, by = "hospitalization_id") |>
  mutate(
    care_pathway_to_icu = tidyr::replace_na(.data$care_pathway_to_icu, "unknown"),
    allowed_ohca_care_pathway = .data$care_pathway_to_icu %in% ALLOWED_OHCA_CARE_PATHWAYS,
    icu_entry_within_24h = !is.na(.data$hours_admission_to_icu) &
      .data$hours_admission_to_icu < MAX_HOURS_ADMISSION_TO_ICU
  )

dx <- diagnosis |>
  transmute(
    hospitalization_id = as.character(.data$hospitalization_id),
    diagnosis_code = as.character(.data$diagnosis_code),
    diagnosis_code_format = as.character(.data$diagnosis_code_format)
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
  distinct(hospitalization_id)

ohca_unrestricted <- all_icu |>
  inner_join(dx_ohca, by = "hospitalization_id") |>
  arrange(.data$admission_dttm, .data$hospitalization_id)

ohca <- ohca_unrestricted |>
  filter(.data$allowed_ohca_care_pathway, .data$icu_entry_within_24h)

if (export_aim1) {
  source(file.path(repo_root, "code", "aim1_hospital_county_export.R"))
  export_aim1_counts(aim1_path, hosp_source, hosp, all_icu, ohca_unrestricted, ohca,
                     adt_min, linkage, hospitalization, diagnosis_source, repo_root, config,
                     as.Date(START_DATE), as.Date(END_DATE) - 1L)
}
if (!export_aim2) quit(save = "no")

dir.create(aim2_dir, recursive = TRUE, showWarnings = FALSE)
readr::write_csv(summarize_hospital_linkage(all_icu, linkage, geography, site_name, ohca$hospitalization_id),
                 aim2_linkage_path)
ohca <- ohca |>
  left_join(select(linkage, hospitalization_id, county_fips, fallback, ambiguous), by = "hospitalization_id")

source(file.path(repo_root, "code", "aim2_hospital_outcomes.R"))
if (mode == "--aim2-aj-export") {
  run_aim2_aj_site(aim2_dir, ohca, patient, adt_min, repo_root, site_name)
  quit(save = "no")
}
if (mode == "--aim2-cox-export") {
  run_aim2_cox_site(aim2_dir, ohca, hosp_source, patient, diagnosis, adt_min,
                   diagnosis_source, repo_root, site_name)
  quit(save = "no")
}
source(file.path(repo_root, "code", "aim2_table1.R"))
source(file.path(repo_root, "code", "aim2_sofa_landmark.R"))
source(file.path(repo_root, "code", "aim2_cif_uncertainty.R"))
run_aim2_site(aim2_dir, ohca, hosp_source, patient, diagnosis, adt_min,
              diagnosis_source, tables_path, file_type, repo_root, site_name)
