required_packages <- c(
  "arrow",
  "cmprsk",
  "dlnm",
  "dplyr",
  "ggplot2",
  "jsonlite",
  "lubridate",
  "nnet",
  "patchwork",
  "purrr",
  "readr",
  "rlang",
  "scales",
  "stringr",
  "survival",
  "tibble",
  "tidyr",
  "tsModel"
)

ensure_user_library <- function(repo_root) {
  version_parts <- strsplit(as.character(getRversion()), "\\.")[[1]]
  version_stub <- paste(version_parts[1], version_parts[2], sep = ".")
  user_lib <- file.path(repo_root, ".r-user-lib", version_stub)
  dir.create(user_lib, recursive = TRUE, showWarnings = FALSE)
  .libPaths(c(user_lib, .libPaths()))
  invisible(user_lib)
}

install_missing_packages <- function(repo_root, packages = required_packages) {
  ensure_user_library(repo_root)
  missing_packages <- packages[!vapply(packages, requireNamespace, quietly = TRUE, FUN.VALUE = logical(1))]
  if (length(missing_packages) > 0) {
    install.packages(
      missing_packages,
      lib = .libPaths()[1],
      repos = "https://packagemanager.posit.co/cran/latest",
      dependencies = TRUE
    )
  }
  invisible(packages)
}

load_project_config <- function(repo_root) {
  config_path <- file.path(repo_root, "config", "config.json")
  if (!file.exists(config_path)) {
    stop("Missing config/config.json. Copy config/config_template.json and update site_name and tables_path.")
  }
  if (requireNamespace("jsonlite", quietly = TRUE)) {
    return(jsonlite::fromJSON(config_path, simplifyVector = TRUE))
  }

  lines <- readLines(config_path, warn = FALSE)
  lines <- trimws(lines)
  lines <- lines[nzchar(lines) & !lines %in% c("{", "}")]
  lines <- sub(",\\s*$", "", lines)
  config <- list()
  for (line in lines) {
    match <- regexec('^"([^"]+)"\\s*:\\s*"(.*)"$', line)
    parts <- regmatches(line, match)[[1]]
    if (length(parts) == 3) {
      config[[parts[[2]]]] <- gsub('\\\\(["\\\\/bfnrt])', "\\1", parts[[3]])
    }
  }
  if (length(config) == 0) {
    stop("Could not parse config/config.json. Install jsonlite or use the simple string-key config template.")
  }
  config
}

validate_site_name <- function(config, repo_root) {
  site_name_raw <- if (is.null(config$site_name) || length(config$site_name) == 0) "" else config$site_name
  site_name <- stringr::str_trim(as.character(site_name_raw))
  geography_path <- file.path(repo_root, "reference", "clif_hospital_geography.csv")

  if (!nzchar(site_name)) stop("config$site_name is required.")
  if (!file.exists(geography_path)) stop("Missing reference/clif_hospital_geography.csv")

  geography_sites <- readr::read_csv(
    geography_path,
    show_col_types = FALSE,
    col_types = readr::cols(.default = readr::col_character())
  ) |>
    dplyr::pull("site_name") |>
    stringr::str_trim()

  if (!site_name %in% geography_sites) {
    stop(
      "config$site_name = '", site_name, "' was not found in reference/clif_hospital_geography.csv. ",
      "Use one of: ", paste(sort(unique(geography_sites)), collapse = ", ")
    )
  }

  invisible(site_name)
}

`%||%` <- function(x, y) {
  if (is.null(x) || length(x) == 0 || (length(x) == 1 && is.na(x))) y else x
}

resolve_tables_path <- function(config) {
  env_path <- Sys.getenv("CLIF_TABLES_PATH", unset = "")
  candidate <- if (nzchar(env_path)) env_path else config$tables_path %||% ""
  if (!nzchar(candidate)) {
    stop("Missing CLIF tables path. Set CLIF_TABLES_PATH or config$config.json tables_path.")
  }
  normalizePath(candidate, winslash = "/", mustWork = TRUE)
}

resolve_file_type <- function(config) {
  file_type <- tolower(trimws(Sys.getenv("CLIF_FILE_TYPE", unset = config$file_type %||% "parquet")))
  if (!file_type %in% c("csv", "parquet")) stop("Unsupported CLIF file_type. Use csv or parquet.")
  file_type
}

read_clif_table <- function(tables_path, file_type, table_name, columns = NULL, required = TRUE,
                            required_columns = character(), optional_columns = character()) {
  path <- file.path(tables_path, sprintf("clif_%s.%s", table_name, file_type))
  if (!file.exists(path)) {
    if (required) stop("Missing CLIF table: ", path)
    return(NULL)
  }
  message("Reading ", basename(path))
  requested <- unique(c(required_columns, columns, optional_columns))
  if (!length(requested)) {
    if (file_type == "parquet") return(tibble::as_tibble(arrow::read_parquet(path)))
    return(readr::read_csv(path, show_col_types = FALSE))
  }

  available <- if (file_type == "parquet") {
    names(arrow::open_dataset(path, format = "parquet"))
  } else {
    names(readr::read_csv(path, n_max = 0L, show_col_types = FALSE))
  }
  missing_required <- setdiff(required_columns, available)
  if (length(missing_required)) {
    stop("Missing required column(s) in ", basename(path), ": ", paste(missing_required, collapse = ", "),
         call. = FALSE)
  }
  selected <- intersect(requested, available)
  missing <- setdiff(columns, available)
  if (length(missing)) {
    warning("Missing requested column(s) in ", basename(path), ": ", paste(missing, collapse = ", "),
            call. = FALSE)
  }

  out <- if (!length(selected)) {
    tibble::tibble()
  } else if (file_type == "parquet") {
    # Parquet metadata can restore data.table, which has different column indexing.
    tibble::as_tibble(arrow::read_parquet(path, col_select = dplyr::all_of(selected)))
  } else {
    col_types <- if ("hospital_id" %in% selected) readr::cols(hospital_id = readr::col_character())
    readr::read_csv(path, col_select = dplyr::all_of(selected), col_types = col_types, show_col_types = FALSE)
  }
  for (column in missing) out[[column]] <- rep(NA, nrow(out))
  out[, intersect(requested, names(out)), drop = FALSE]
}

as_utc_datetime <- function(x) {
  lubridate::as_datetime(x, tz = "UTC")
}

as_clif_date <- function(x) {
  if (inherits(x, "Date")) return(x)
  date_part <- stringr::str_extract(as.character(x), "^\\d{4}-\\d{2}-\\d{2}")
  as.Date(date_part)
}

normalize_category <- function(x) {
  x |>
    tidyr::replace_na("") |>
    as.character() |>
    stringr::str_squish() |>
    stringr::str_to_lower()
}

is_black_race <- function(x) {
  normalize_category(x) %in% c("black", "black or african american", "african american")
}

is_male <- function(x) {
  normalize_category(x) == "male"
}

is_female <- function(x) {
  normalize_category(x) == "female"
}

is_hispanic_ethnicity <- function(x) {
  ethnicity <- normalize_category(x)
  stringr::str_detect(ethnicity, "hispanic|latino|latina|latinx") &
    !stringr::str_detect(ethnicity, "not hispanic|non[- ]?hispanic|not latino|non[- ]?latino")
}

is_non_hispanic_ethnicity <- function(x) {
  ethnicity <- normalize_category(x)
  stringr::str_detect(ethnicity, "not hispanic|non[- ]?hispanic|not latino|non[- ]?latino") &
    !is_hispanic_ethnicity(x)
}

is_expired_discharge <- function(x) {
  stringr::str_detect(normalize_category(x), "expired|death|dead")
}

derive_poa_flag <- function(df, diagnosis_source = "") {
  if ("poa_present" %in% names(df)) {
    raw <- df$poa_present
    numeric_flag <- suppressWarnings(as.integer(as.character(raw)))
    char_flag <- stringr::str_to_upper(as.character(raw))
    return(ifelse(!is.na(numeric_flag), numeric_flag == 1L, char_flag %in% c("Y", "YES", "TRUE", "T", "1")))
  }
  if (identical(diagnosis_source, "admission_diagnosis")) return(rep(TRUE, nrow(df)))
  rep(FALSE, nrow(df))
}

derive_ohca_mechanism <- function(dx, hospitalization_ids = NULL, diagnosis_source = "") {
  if (is.null(dx) || nrow(dx) == 0) {
    out <- tibble::tibble(
      hospitalization_id = as.character(hospitalization_ids %||% character()),
      ohca_mechanism = "unclear_other",
      ohca_mechanism_detail = NA_character_
    )
    return(out)
  }

  dx2 <- dx |>
    dplyr::mutate(
      hospitalization_id = as.character(.data$hospitalization_id),
      diagnosis_code = if ("diagnosis_code" %in% names(dx)) as.character(.data$diagnosis_code) else NA_character_,
      diagnosis_code_format = if ("diagnosis_code_format" %in% names(dx)) as.character(.data$diagnosis_code_format) else NA_character_,
      diagnosis_code_clean = .data$diagnosis_code |>
        tidyr::replace_na("") |>
        as.character() |>
        stringr::str_to_upper() |>
        stringr::str_replace_all("[^A-Z0-9]", ""),
      diagnosis_code_format = dplyr::if_else(
        nchar(tidyr::replace_na(.data$diagnosis_code_format, "")) > 0,
        stringr::str_to_upper(.data$diagnosis_code_format),
        dplyr::if_else(stringr::str_detect(.data$diagnosis_code_clean, "^[A-Z]"), "ICD10", "ICD9")
      ),
      poa_flag = derive_poa_flag(dx, diagnosis_source),
      icd10 = stringr::str_detect(.data$diagnosis_code_format, "10"),
      icd9 = stringr::str_detect(.data$diagnosis_code_format, "9")
    ) |>
    dplyr::filter(.data$poa_flag, nzchar(.data$diagnosis_code_clean))

  if (!is.null(hospitalization_ids)) {
    dx2 <- dx2 |> dplyr::filter(.data$hospitalization_id %in% as.character(hospitalization_ids))
  }

  flags <- dx2 |>
    dplyr::mutate(
      mechanism = dplyr::case_when(
        .data$icd10 & stringr::str_detect(.data$diagnosis_code_clean, "^(T36|T37|T38|T39|T40|T41|T42|T43|T44|T45|T46|T47|T48|T49|T50|T51|T52|T53|T54|T55|T56|T57|T58|T59|T60|T61|T62|T63|T64|T65)") ~ "overdose_toxicologic",
        .data$icd9 & stringr::str_detect(.data$diagnosis_code_clean, "^(96[0-9]|97[0-9]|98[0-9])") ~ "overdose_toxicologic",
        .data$icd10 & stringr::str_detect(.data$diagnosis_code_clean, "^(S|T0[7-9]|T1[0-4]|T2|T3|T6[6-9]|T7|T8|V|W|X[0-5]|Y0)") ~ "trauma",
        .data$icd9 & stringr::str_detect(.data$diagnosis_code_clean, "^(8[0-9][0-9]|9[0-5][0-9])") ~ "trauma",
        .data$icd10 & stringr::str_detect(.data$diagnosis_code_clean, "^(J|I26|T17|T71|W65|W66|W67|W68|W69|W70|W71|W72|W73|W74|X71)") ~ "respiratory_asphyxial",
        .data$icd9 & stringr::str_detect(.data$diagnosis_code_clean, "^(4[6-9][0-9]|50[0-8]|4151|9941)") ~ "respiratory_asphyxial",
        .data$icd10 & stringr::str_detect(.data$diagnosis_code_clean, "^(I2[0-5]|I3|I4|I50|I7[01])") ~ "cardiac",
        .data$icd9 & stringr::str_detect(.data$diagnosis_code_clean, "^(41[0-4]|42[0-9]|428|441)") ~ "cardiac",
        .data$icd10 & stringr::str_detect(.data$diagnosis_code_clean, "^(I6|G4[0-1]|G93)") ~ "neurologic",
        .data$icd9 & stringr::str_detect(.data$diagnosis_code_clean, "^(43[0-8]|345|348)") ~ "neurologic",
        .data$icd10 & stringr::str_detect(.data$diagnosis_code_clean, "^(A4[0-1]|R65|J1[0-8]|N39)") ~ "sepsis_infection",
        .data$icd9 & stringr::str_detect(.data$diagnosis_code_clean, "^(038|9959|48[0-7]|5990)") ~ "sepsis_infection",
        .data$icd10 & stringr::str_detect(.data$diagnosis_code_clean, "^(E1[0-4]|E8[3-7])") ~ "metabolic_electrolyte",
        .data$icd9 & stringr::str_detect(.data$diagnosis_code_clean, "^(25[0-1]|27[5-6])") ~ "metabolic_electrolyte",
        TRUE ~ NA_character_
      )
    ) |>
    dplyr::filter(!is.na(.data$mechanism))

  priority <- c(
    "trauma",
    "overdose_toxicologic",
    "respiratory_asphyxial",
    "cardiac",
    "neurologic",
    "sepsis_infection",
    "metabolic_electrolyte"
  )

  mech <- flags |>
    dplyr::mutate(priority = match(.data$mechanism, priority)) |>
    dplyr::arrange(.data$hospitalization_id, .data$priority, .data$diagnosis_code_clean) |>
    dplyr::group_by(.data$hospitalization_id) |>
    dplyr::summarise(
      ohca_mechanism = dplyr::first(.data$mechanism),
      ohca_mechanism_detail = paste(sort(unique(paste0(.data$mechanism, ":", .data$diagnosis_code_clean))), collapse = " | "),
      .groups = "drop"
    )

  all_ids <- tibble::tibble(hospitalization_id = as.character(hospitalization_ids %||% unique(dx2$hospitalization_id)))
  all_ids |>
    dplyr::left_join(mech, by = "hospitalization_id") |>
    dplyr::mutate(
      ohca_mechanism = tidyr::replace_na(.data$ohca_mechanism, "unclear_other")
    )
}

normalize_county_fips <- function(x) {
  clean <- x |>
    tidyr::replace_na("") |>
    as.character() |>
    stringr::str_replace("\\.0$", "") |>
    stringr::str_replace_all("[^0-9]", "") |>
    stringr::str_trim() |>
    stringr::str_pad(width = 5, side = "left", pad = "0") |>
    stringr::str_sub(-5)
  dplyr::na_if(clean, "00000")
}

normalize_hospital_id <- function(x) {
  clean <- as.character(tidyr::replace_na(x, ""))
  clean <- stringr::str_trim(clean)
  dplyr::na_if(clean, "")
}

parse_pipe_set <- function(x) {
  if (is.null(x) || is.na(x) || !nzchar(as.character(x))) return(character())
  out <- unlist(strsplit(as.character(x), "\\|", fixed = FALSE))
  out <- trimws(out)
  out[nzchar(out)]
}

build_hospital_id_lookup <- function(adt) {
  if (!"hospital_id" %in% names(adt)) {
    return(tibble::tibble(hospitalization_id = character(), hospital_id = character()))
  }
  out <- adt |>
    dplyr::transmute(
      hospitalization_id = as.character(.data$hospitalization_id),
      hospital_id = normalize_hospital_id(.data$hospital_id),
      in_dttm = if ("in_dttm" %in% names(adt)) as_utc_datetime(.data$in_dttm) else as.POSIXct(NA)
    ) |>
    dplyr::filter(!is.na(.data$hospital_id)) |>
    dplyr::arrange(.data$hospitalization_id, .data$in_dttm, .data$hospital_id) |>
    dplyr::distinct(.data$hospitalization_id, .keep_all = TRUE) |>
    dplyr::select("hospitalization_id", "hospital_id")
  out
}

get_site_geography <- function(repo_root, config) {
  site_name <- stringr::str_trim(as.character(config$site_name %||% ""))
  geography_path <- file.path(repo_root, "reference", "clif_hospital_geography.csv")

  if (!nzchar(site_name)) stop("config$site_name is required for hospital county assignment.")
  if (!file.exists(geography_path)) stop("Missing reference/clif_hospital_geography.csv")

  geo <- readr::read_csv(geography_path, show_col_types = FALSE, col_types = readr::cols(.default = readr::col_character())) |>
    dplyr::filter(stringr::str_trim(.data$site_name) == .env$site_name) |>
    dplyr::mutate(
      hospital_id = normalize_hospital_id(.data$hospital_id),
      hospital_county_fips = normalize_county_fips(.data$hospital_county_fips)
    )

  if (nrow(geo) == 0) {
    stop("No rows for site_name = '", site_name, "' in reference/clif_hospital_geography.csv")
  }

  default <- geo[1, , drop = FALSE]
  list(
    site_name = site_name,
    source = "site_hospital_geography",
    default_hospital_id = default$hospital_id[[1]],
    default_hospital_county_fips = default$hospital_county_fips[[1]],
    geography = geo
  )
}

# Resolve the first ICU hospital for both federated analyses.
first_icu_hospital_county <- function(all_icu, adt, repo_root, config) {
  geography <- get_site_geography(repo_root, config)$geography
  if (anyNA(geography$hospital_county_fips)) stop("Missing county in the hospital crosswalk.")
  key_number <- function(x) sub("[.]0+$", "", x)
  hospital_numbers <- key_number(normalize_hospital_id(geography$hospital_number))
  stopifnot(!anyDuplicated(tolower(geography$hospital_id)),
            !anyDuplicated(hospital_numbers, incomparables = NA_character_))
  first_icu <- adt |>
    mutate(hospital_id = normalize_hospital_id(.data$hospital_id)) |>
    filter(stringr::str_detect(tolower(.data$location_category), "icu")) |>
    inner_join(select(all_icu, hospitalization_id, first_icu_in),
               by = c("hospitalization_id", "in_dttm" = "first_icu_in")) |>
    group_by(hospitalization_id) |>
    summarise(
      ambiguous = n_distinct(hospital_id, na.rm = TRUE) > 1L,
      observed_hospital_ids = na_if(paste(sort(unique(hospital_id[!is.na(hospital_id)])), collapse = "|"), ""),
      hospital_id = if (!ambiguous) first(hospital_id[!is.na(hospital_id)]) else NA_character_,
      .groups = "drop"
    )
  all <- select(all_icu, hospitalization_id) |>
    left_join(first_icu, by = "hospitalization_id")
  stopifnot(!anyDuplicated(all$hospitalization_id))
  key <- match(tolower(all$hospital_id), tolower(geography$hospital_id))
  key <- coalesce(key, match(key_number(all$hospital_id), hospital_numbers, incomparables = NA_character_))
  aliases_path <- config$hospital_id_aliases_path %||% ""
  if (nzchar(aliases_path)) {
    aliases_path <- path.expand(aliases_path)
    if (!grepl("^(/|[A-Za-z]:/|\\\\)", aliases_path)) aliases_path <- file.path(repo_root, aliases_path)
    aliases <- readr::read_csv(aliases_path, show_col_types = FALSE,
                              col_types = readr::cols(.default = readr::col_character()))
    if (!all(c("observed_hospital_id", "hospital_id") %in% names(aliases))) {
      stop("Hospital ID aliases CSV requires observed_hospital_id and hospital_id columns.", call. = FALSE)
    }
    observed <- tolower(normalize_hospital_id(aliases$observed_hospital_id))
    target <- match(tolower(normalize_hospital_id(aliases$hospital_id)), tolower(geography$hospital_id))
    if (anyNA(observed) || anyDuplicated(observed) || anyNA(target)) {
      stop("Hospital ID aliases need unique, nonblank observed IDs and canonical IDs for the configured site.",
           call. = FALSE)
    }
    existing <- coalesce(match(observed, tolower(geography$hospital_id)),
                         match(key_number(observed), hospital_numbers, incomparables = NA_character_))
    if (any(!is.na(existing) & existing != target)) {
      stop("Hospital ID aliases cannot change an existing hospital mapping.", call. = FALSE)
    }
    key <- coalesce(key, target[match(tolower(all$hospital_id), observed)])
  }
  county <- geography$hospital_county_fips[key]
  unique_counties <- unique(geography$hospital_county_fips)
  fallback <- is.na(county) & length(unique_counties) == 1L
  county[fallback] <- unique_counties[[1L]]
  mutate(all, county_fips = county, fallback,
         matched_hospital_id = geography$hospital_id[key],
         hospital_linkage_status = case_when(
           ambiguous %in% TRUE ~ "ambiguous_id",
           is.na(hospital_id) ~ "missing_id",
           is.na(matched_hospital_id) ~ "unmapped_id",
           TRUE ~ "matched"
         ))
}

summarize_hospital_linkage <- function(all_icu, linkage, geography, site, ohca_ids = NULL) {
  report <- select(all_icu, hospitalization_id, admission_date) |>
    left_join(linkage, by = "hospitalization_id", relationship = "one-to-one") |>
    mutate(ohca = if (is.null(ohca_ids)) NA else hospitalization_id %in% ohca_ids) |>
    group_by(observed_hospital_ids, matched_hospital_id, county_fips,
             hospital_linkage_status, single_county_fallback = fallback) |>
    summarise(n_icu_admissions = n(), n_ohca_admissions = sum(ohca),
              first_admission_date = min(admission_date), last_admission_date = max(admission_date),
              .groups = "drop")
  configured_not_seen <- geography |>
    anti_join(report, by = c("hospital_id" = "matched_hospital_id")) |>
    transmute(matched_hospital_id = hospital_id, county_fips = hospital_county_fips,
              hospital_linkage_status = "configured_not_seen", single_county_fallback = FALSE,
              n_icu_admissions = 0L, n_ohca_admissions = if (is.null(ohca_ids)) NA_integer_ else 0L)
  bind_rows(report, configured_not_seen) |>
    mutate(site_name = site, requires_site_confirmation = hospital_linkage_status %in%
             c("missing_id", "ambiguous_id", "unmapped_id"), .before = 1) |>
    arrange(hospital_linkage_status, matched_hospital_id, observed_hospital_ids)
}

report_hospital_preflight <- function(report, path, site) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  readr::write_csv(report, path)
  flagged <- filter(report, requires_site_confirmation)
  if (nrow(flagged)) {
    missing_county <- sum(flagged$n_icu_admissions[is.na(flagged$county_fips)])
    message("Hospital ID preflight [", site, "]: ", sum(flagged$n_icu_admissions),
            " ICU admissions need site confirmation (", missing_county,
            " without an assigned county). See ", path)
    if (site == "RUMC" && any(flagged$hospital_linkage_status == "unmapped_id")) {
      message("Rush: confirm the de-identified first-ICU hospital ID against the local facility roster and confirm its county.")
    }
  } else {
    message("Hospital ID preflight [", site, "]: all ", sum(report$n_icu_admissions),
            " observed ICU admissions matched. See ", path)
  }
}

apply_site_county_assignment <- function(df, repo_root, config, hospital_id_col = "hospital_id", county_col = "county_fips") {
  site_geo <- get_site_geography(repo_root, config)
  geo <- site_geo$geography
  out <- df

  if (!hospital_id_col %in% names(out)) out[[hospital_id_col]] <- NA_character_
  out[[hospital_id_col]] <- normalize_hospital_id(out[[hospital_id_col]])
  out[[county_col]] <- normalize_county_fips(out[[county_col]])
  out$home_county_fips <- out[[county_col]]
  out$county_fips_was_overridden <- 0L
  out$county_fips_geocode_reason <- "same_or_adjacent_home_county"
  out$assigned_hospital_id <- out[[hospital_id_col]]
  out$assigned_hospital_county_fips <- NA_character_
  out$hospital_metadata_source <- site_geo$source

  geo_by_id <- split(geo, geo$hospital_id)

  for (i in seq_len(nrow(out))) {
    hospital_id <- out[[hospital_id_col]][[i]]
    hospital_meta <- if (!is.na(hospital_id) && hospital_id %in% names(geo_by_id)) geo_by_id[[hospital_id]][1, , drop = FALSE] else NULL

    if (is.null(hospital_meta)) {
      hospital_meta <- geo[1, , drop = FALSE]
      out$assigned_hospital_id[[i]] <- site_geo$default_hospital_id
    }

    hospital_county <- hospital_meta$hospital_county_fips[[1]]
    adjacent <- parse_pipe_set(hospital_meta$adjacent_county_fips[[1]])
    local_counties <- unique(c(hospital_county, adjacent))
    out$assigned_hospital_county_fips[[i]] <- hospital_county

    home_county <- out$home_county_fips[[i]]
    if (is.na(home_county)) {
      out[[county_col]][[i]] <- hospital_county
      out$county_fips_was_overridden[[i]] <- 1L
      out$county_fips_geocode_reason[[i]] <- "missing_home_county_overridden_to_hospital"
    } else if (!home_county %in% local_counties) {
      out[[county_col]][[i]] <- hospital_county
      out$county_fips_was_overridden[[i]] <- 1L
      out$county_fips_geocode_reason[[i]] <- "nonlocal_home_county_overridden_to_hospital"
    }
  }

  out
}

read_exposome_daymet <- function(repo_root, filename, value_col) {
  path <- file.path(repo_root, "exposome", filename)
  if (!file.exists(path)) stop("Missing exposome file: ", path)
  arrow::read_parquet(path) |>
    dplyr::transmute(
      county_fips = normalize_county_fips(.data$geoid),
      admission_date = as.Date(.data$date),
      !!value_col := suppressWarnings(as.numeric(.data[[value_col]]))
    )
}

read_exposome_pollution <- function(repo_root, filename, value_col) {
  path <- file.path(repo_root, "exposome", filename)
  if (!file.exists(path)) stop("Missing exposome file: ", path)
  readr::read_csv(path, show_col_types = FALSE, col_types = readr::cols(.default = readr::col_guess(), GEOID = readr::col_character())) |>
    dplyr::transmute(
      county_fips = normalize_county_fips(.data$GEOID),
      year = as.integer(.data$year),
      !!value_col := suppressWarnings(as.numeric(.data[[value_col]]))
    )
}

safe_pct <- function(x, denom) {
  if (length(denom) == 1L) {
    if (is.na(denom) || denom <= 0) return(rep(NA_real_, length(x)))
    return(100 * x / denom)
  }
  ifelse(denom > 0, 100 * x / denom, NA_real_)
}

fmt_n_pct <- function(n, denom) {
  sprintf("%s (%.1f%%)", format(n, big.mark = ","), safe_pct(n, denom))
}

fmt_median_iqr <- function(x) {
  sprintf(
    "%.1f [%.1f, %.1f]",
    stats::median(x, na.rm = TRUE),
    stats::quantile(x, 0.25, na.rm = TRUE, names = FALSE),
    stats::quantile(x, 0.75, na.rm = TRUE, names = FALSE)
  )
}

make_dlnm_lag_temperature_surface <- function(pred, grid, label, model, reference, center, hot_temp, effect_prefix = "rr", extra_cols = NULL) {
  if (is.null(pred$matRRfit) || is.null(pred$matRRlow) || is.null(pred$matRRhigh)) return(NULL)

  lag_names <- colnames(pred$matRRfit)
  if (is.null(lag_names)) lag_names <- paste0("lag", seq_len(ncol(pred$matRRfit)) - 1L)
  lag_values <- suppressWarnings(as.integer(gsub("[^0-9]", "", lag_names)))
  if (any(!is.finite(lag_values))) lag_values <- seq_len(ncol(pred$matRRfit)) - 1L

  out <- expand.grid(
    tmax_mean_c = grid,
    lag = lag_values,
    KEEP.OUT.ATTRS = FALSE,
    stringsAsFactors = FALSE
  )

  out$stratum <- label
  out$model <- model
  out$reference_type <- reference
  out$reference_temp_c <- center
  out$hot_temp_c <- hot_temp
  out$lag_label <- paste0("Lag ", out$lag)
  out[[effect_prefix]] <- as.numeric(pred$matRRfit)
  out[[paste0(effect_prefix, "_low")]] <- as.numeric(pred$matRRlow)
  out[[paste0(effect_prefix, "_high")]] <- as.numeric(pred$matRRhigh)
  out[[paste0("log_", effect_prefix)]] <- log(out[[effect_prefix]])
  out[[paste0("log_", effect_prefix, "_se")]] <- (
    log(out[[paste0(effect_prefix, "_high")]]) - log(out[[paste0(effect_prefix, "_low")]])
  ) / (2 * 1.96)

  if (!is.null(extra_cols)) {
    for (name in names(extra_cols)) out[[name]] <- extra_cols[[name]]
  }

  leading <- c(names(extra_cols), "stratum", "model", "reference_type", "reference_temp_c", "hot_temp_c", "tmax_mean_c", "lag", "lag_label")
  out[, c(leading[leading %in% names(out)], setdiff(names(out), leading)), drop = FALSE]
}

make_dlnm_contrast_summary <- function(pred, grid, source_x, label, model, reference, center, probs = c(0.90, 0.95, 0.99), effect_prefix = "rr", extra_cols = NULL) {
  if (is.null(pred$allRRfit) || is.null(pred$allRRlow) || is.null(pred$allRRhigh)) return(NULL)
  probs <- probs[is.finite(probs) & probs > 0 & probs < 1]
  if (length(probs) == 0L) return(NULL)

  rows <- lapply(probs, function(prob) {
    contrast_temp <- grid[which.min(abs(grid - stats::quantile(source_x, probs = prob, na.rm = TRUE, names = FALSE, type = 7)))]
    contrast_index <- which.min(abs(grid - contrast_temp))
    effect <- as.numeric(pred$allRRfit[contrast_index])
    effect_low <- as.numeric(pred$allRRlow[contrast_index])
    effect_high <- as.numeric(pred$allRRhigh[contrast_index])
    out <- data.frame(
      stratum = label,
      model = model,
      reference_type = reference,
      reference_temp_c = center,
      contrast_percentile = as.integer(round(prob * 100)),
      contrast_label = paste0(as.integer(round(prob * 100)), "th percentile"),
      contrast_temp_c = contrast_temp,
      stringsAsFactors = FALSE
    )
    out[[paste0("cumulative_", effect_prefix)]] <- effect
    out[[paste0("cumulative_", effect_prefix, "_low")]] <- effect_low
    out[[paste0("cumulative_", effect_prefix, "_high")]] <- effect_high
    out[[paste0("log_", effect_prefix)]] <- log(effect)
    out[[paste0("log_", effect_prefix, "_se")]] <- (log(effect_high) - log(effect_low)) / (2 * 1.96)
    out
  })

  out <- do.call(rbind, rows)
  if (!is.null(extra_cols)) {
    for (name in names(extra_cols)) out[[name]] <- extra_cols[[name]]
  }

  leading <- c(names(extra_cols), "stratum", "model", "reference_type", "reference_temp_c", "contrast_percentile", "contrast_label", "contrast_temp_c")
  out[, c(leading[leading %in% names(out)], setdiff(names(out), leading)), drop = FALSE]
}

write_dlnm_lag_temperature_surface_pdf <- function(surface, path, effect_col = "rr", title_prefix = "DLNM") {
  if (is.null(surface) || nrow(surface) == 0L || !effect_col %in% names(surface)) return(FALSE)

  required <- c("stratum", "model", "reference_type", "tmax_mean_c", "lag", effect_col)
  if (!all(required %in% names(surface))) return(FALSE)

  surface <- surface[is.finite(surface$tmax_mean_c) & is.finite(surface$lag) & is.finite(surface[[effect_col]]), , drop = FALSE]
  if (nrow(surface) == 0L) return(FALSE)

  group_keys <- unique(surface[, c("stratum", "model", "reference_type"), drop = FALSE])
  grDevices::pdf(path, width = 8.5, height = 7)
  on.exit(grDevices::dev.off(), add = TRUE)

  for (i in seq_len(nrow(group_keys))) {
    key <- group_keys[i, , drop = FALSE]
    dat <- surface[
      surface$stratum == key$stratum &
        surface$model == key$model &
        surface$reference_type == key$reference_type,
      ,
      drop = FALSE
    ]
    temps <- sort(unique(dat$tmax_mean_c))
    lags <- sort(unique(dat$lag))
    if (length(temps) < 2L || length(lags) < 2L) next

    z <- matrix(NA_real_, nrow = length(temps), ncol = length(lags))
    temp_index <- match(dat$tmax_mean_c, temps)
    lag_index <- match(dat$lag, lags)
    z[cbind(temp_index, lag_index)] <- dat[[effect_col]]
    if (all(is.na(z))) next

    zlim <- range(z, finite = TRUE)
    graphics::persp(
      x = temps,
      y = lags,
      z = z,
      theta = 35,
      phi = 25,
      expand = 0.65,
      col = "lightblue",
      border = "grey70",
      ticktype = "detailed",
      xlab = "Temperature (C)",
      ylab = "Lag day",
      zlab = "Relative risk",
      zlim = zlim,
      main = paste(title_prefix, key$stratum, key$model, key$reference_type, sep = " | ")
    )
  }

  TRUE
}
