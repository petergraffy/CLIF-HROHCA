#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(dplyr))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L)
  stop("Usage: Rscript code/post_processing/reconcile_aim_cohorts.R AIM1_RETURN_DIR AIM2_POOLED_DIR OUTPUT_CSV")

read_aim1 <- function(pattern, empty = NULL) {
  paths <- list.files(args[1L], pattern = pattern, full.names = TRUE, recursive = TRUE)
  if (!length(paths)) {
    if (!is.null(empty)) return(empty)
    stop("No Aim 1 files matching ", pattern)
  }
  bind_rows(lapply(paths, readr::read_csv, show_col_types = FALSE))
}
aim1 <- read_aim1("[.]flow[.]csv$") |>
  filter(step %in% c("eligible_ohca_icu_entry_lt_24h", "eligible_ohca_with_county")) |>
  transmute(site = site_name, stage = if_else(step == "eligible_ohca_with_county",
                                             "hospital_county_assigned", "eligible_ohca"),
            aim1_n = n_hospitalizations)
transfers <- read_aim1("[.]transfers[.]csv$",
                       empty = tibble(site_name = character(), admission_source = character(),
                                      ohca_admissions = integer(), n_ohca_acute_transfer_out = integer())) |>
  group_by(site = site_name) |>
  summarise(aim1_outside_hospital_admissions = sum(ohca_admissions[admission_source == "outside_hospital"]),
            aim1_acute_transfer_out_any_time = sum(n_ohca_acute_transfer_out), .groups = "drop")
aim2 <- readr::read_csv(file.path(args[2L], "site_cohort_flow.csv"), show_col_types = FALSE)
stopifnot(!anyDuplicated(select(aim1, site, stage)), !anyDuplicated(select(aim2, site, stage)))
flow <- full_join(aim1, aim2, by = c("site", "stage")) |>
  left_join(transfers, by = "site") |>
  mutate(count_check = case_when(
    stage %in% c("eligible_ohca", "hospital_county_assigned") & is.na(aim1_n) ~ "aim1_return_missing",
    is.na(n_hospitalizations) ~ "aim2_return_missing",
    is.na(aim1_n) ~ "aim2_only_stage",
    aim1_n != n_hospitalizations ~ "count_mismatch",
    TRUE ~ "match"
  )) |>
  arrange(site, stage)
readr::write_csv(flow, args[3L])
if (any(flow$count_check %in% c("aim1_return_missing", "aim2_return_missing", "count_mismatch")))
  stop("Aim 1 and Aim 2 cohort returns need reconciliation. See ", args[3L], call. = FALSE)
