#!/usr/bin/env Rscript

required_packages <- c("readr", "dplyr", "stringr", "writexl")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages) > 0) {
  stop("Missing required packages: ", paste(missing_packages, collapse = ", "), call. = FALSE)
}

repo_root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
pooled_dir <- file.path(repo_root, "output", "final", "federated_pooled")
figure_dir <- file.path(repo_root, "output", "final", "manuscript_figures")
table_dir <- file.path(repo_root, "output", "final", "manuscript_tables")
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

read_required <- function(path) {
  if (!file.exists(path)) stop("Missing required file: ", path, call. = FALSE)
  readr::read_csv(path, show_col_types = FALSE)
}

fmt_rr <- function(rr, low, high) {
  sprintf("%.2f (%.2f, %.2f)", rr, low, high)
}

fmt_i2 <- function(i2) {
  ifelse(is.finite(i2), sprintf("%.0f%%", i2), "")
}

pretty_analysis <- function(export_family) {
  dplyr::recode(
    export_family,
    rate_dlnm = "Daily OHCA ICU admission rate DLNM",
    count_dlnm = "Daily OHCA ICU admission count DLNM",
    case_crossover_dlnm = "Time-stratified case-crossover DLNM",
    case_crossover_lag0 = "Lag-0 time-stratified case-crossover",
    .default = export_family
  )
}

pretty_model <- function(model) {
  dplyr::case_when(
    model %in% c("rate_median_humidity_adjusted", "primary_humidity_adjusted") ~
      "Median reference; humidity adjusted",
    model %in% c("rate_median_humidity_pollution_adjusted", "sensitivity_humidity_pollution_adjusted") ~
      "Median reference; humidity + NO2/PM2.5 adjusted",
    model %in% c("rate_mrt_humidity_pollution_adjusted", "sensitivity_mrt_reference") ~
      "MRT reference; humidity + NO2/PM2.5 adjusted",
    TRUE ~ stringr::str_replace_all(model, "_", " ")
  )
}

model_order <- c(
  "rate_dlnm|rate_median_humidity_adjusted",
  "rate_dlnm|rate_median_humidity_pollution_adjusted",
  "rate_dlnm|rate_mrt_humidity_pollution_adjusted",
  "count_dlnm|primary_humidity_adjusted",
  "count_dlnm|sensitivity_humidity_pollution_adjusted",
  "count_dlnm|sensitivity_mrt_reference",
  "case_crossover_dlnm|primary_humidity_adjusted",
  "case_crossover_dlnm|sensitivity_humidity_pollution_adjusted",
  "case_crossover_dlnm|sensitivity_mrt_reference",
  "case_crossover_lag0|primary_humidity_adjusted",
  "case_crossover_lag0|sensitivity_humidity_pollution_adjusted",
  "case_crossover_lag0|sensitivity_mrt_reference"
)

overall_results <- read_required(file.path(pooled_dir, "pooled_dlnm_random_effects_results.csv")) |>
  dplyr::filter(
    .data$stratum == "Overall",
    .data$export_family %in% c("rate_dlnm", "count_dlnm", "case_crossover_dlnm", "case_crossover_lag0")
  ) |>
  dplyr::mutate(
    order_key = paste(.data$export_family, .data$model, sep = "|"),
    order_id = match(.data$order_key, model_order),
    table_section = dplyr::if_else(.data$export_family == "rate_dlnm" & .data$model == "rate_median_humidity_adjusted", "Primary model", "Sensitivity model"),
    analysis = pretty_analysis(.data$export_family),
    model_specification = pretty_model(.data$model),
    reference = dplyr::if_else(.data$reference_type == "mrt", "Minimum-risk temperature", "Site-specific median Tmax"),
    contrast = dplyr::if_else(.data$reference_type == "mrt", "Cumulative heat effect versus MRT", "Cumulative heat effect versus site-specific median"),
    lag_window = dplyr::case_when(
      .data$export_family == "case_crossover_lag0" ~ "Lag 0",
      TRUE ~ "Lag 0-5 days"
    ),
    `RR (95% CI)` = fmt_rr(.data$rr, .data$rr_low, .data$rr_high),
    `I2` = fmt_i2(.data$i2)
  ) |>
  dplyr::arrange(.data$order_id) |>
  dplyr::transmute(
    Section = .data$table_section,
    Analysis = .data$analysis,
    `Model specification` = .data$model_specification,
    Reference = .data$reference,
    Contrast = .data$contrast,
    `Lag window` = .data$lag_window,
    `Sites, n` = .data$k_sites,
    `RR (95% CI)` = .data$`RR (95% CI)`,
    `I2` = .data$`I2`
  )

lag_path <- file.path(figure_dir, "sensitivity_rate_dlnm_lag_window_forest_source.csv")
lag_windows <- read_required(lag_path) |>
  dplyr::arrange(.data$lag_end) |>
  dplyr::mutate(
    Section = "Lag-window diagnostic",
    Analysis = "Daily OHCA ICU admission rate DLNM",
    `Model specification` = "Lag-window diagnostic; hot temperature versus median",
    Reference = "Site-specific median Tmax",
    Contrast = "Cumulative heat effect over specified lag window",
    `Lag window` = .data$lag_label,
    `Sites, n` = .data$k_sites,
    `RR (95% CI)` = fmt_rr(.data$rr, .data$rr_low, .data$rr_high),
    `I2` = fmt_i2(.data$i2)
  ) |>
  dplyr::select(
    "Section",
    "Analysis",
    "Model specification",
    "Reference",
    "Contrast",
    "Lag window",
    "Sites, n",
    "RR (95% CI)",
    "I2"
  )

supplement_table <- dplyr::bind_rows(overall_results, lag_windows)

csv_path <- file.path(table_dir, "supplement_table_sensitivity_analysis_rrs.csv")
md_path <- file.path(table_dir, "supplement_table_sensitivity_analysis_rrs.md")
xlsx_path <- file.path(table_dir, "supplement_table_sensitivity_analysis_rrs.xlsx")

readr::write_csv(supplement_table, csv_path)
writexl::write_xlsx(list("Sensitivity RRs" = supplement_table), xlsx_path)

md_cols <- names(supplement_table)
md_lines <- c(
  paste0("| ", paste(md_cols, collapse = " | "), " |"),
  paste0("|", paste(rep("---", length(md_cols)), collapse = "|"), "|")
)
for (i in seq_len(nrow(supplement_table))) {
  vals <- supplement_table[i, md_cols]
  vals <- vapply(vals, function(x) {
    x <- ifelse(is.na(x), "", as.character(x))
    stringr::str_replace_all(x, "\\|", "/")
  }, character(1))
  md_lines <- c(md_lines, paste0("| ", paste(vals, collapse = " | "), " |"))
}
writeLines(md_lines, md_path)

message("Wrote sensitivity RR supplement table to ", csv_path, ", ", md_path, ", and ", xlsx_path)
