#!/usr/bin/env Rscript

prepare_site_return <- function(run_dir, output_dir, site) {
  aim1_files <- paste0(site, "_county_day.csv.", c("audit", "flow", "hospital_linkage"), ".csv")
  aim1_models <- sprintf("%s_aim1_%dc.rds", site, 30:35)
  aim2_files <- c(
    "aalen_johansen.csv", "aalen_johansen_temperature_threshold.csv",
    "cif_bootstrap_failures.csv", "cif_bootstrap_se.csv", "cif_bootstrap_status.csv",
    "cohort_flow.csv", "coverage.csv", "cox_covariate_estimates.csv", "covid_era_coverage.csv", "covid_era_estimates.csv",
    "covid_era_model_status.csv", "day28_risk_difference_se.csv", "ed_pathway_coverage.csv",
    "ed_pathway_estimates.csv", "ed_pathway_model_status.csv", "estimates.csv", "hospital_linkage.csv",
    "model_status.csv", "proportional_hazards.csv", "sofa_landmark_coverage.csv",
    "sofa_landmark_domain_counts.csv", "sofa_landmark_domains.csv", "sofa_landmark_estimates.csv",
    "sofa_landmark_status.csv", "specification.txt", "standardized_cif.csv", "standardized_day28.csv",
    "table1_continuous_summary.csv", "table1_demographics.csv", "table1_discharge_outcomes.csv",
    "table1_distributions.csv", "temperature_parameters.csv", "vfd_status.csv"
  )
  notes_file <- paste0(site, "_rerun_notes.txt")
  files <- c(file.path("aim1", aim1_files), file.path("aim2", aim2_files), notes_file)
  files <- files[file.exists(file.path(run_dir, files))]
  if (file.exists(output_dir)) stop("Choose a new return directory: ", output_dir, call. = FALSE)
  dir.create(dirname(output_dir), recursive = TRUE, showWarnings = FALSE)
  stage <- tempfile(".model-return-", tmpdir = dirname(output_dir))
  on.exit(unlink(stage, recursive = TRUE), add = TRUE)
  dir.create(file.path(stage, "aim1"), recursive = TRUE)
  dir.create(file.path(stage, "aim2"))
  for (name in aim1_models) {
    result <- readRDS(file.path(run_dir, "aim1", name))
    if (!identical(result$format_version, 1L) || !identical(result$site, site) ||
        !identical(name, sprintf("%s_aim1_%dc.rds", result$site, result$signature$hot_c))) {
      stop("Unexpected Aim 1 model result in ", name, call. = FALSE)
    }
    result$coverage <- NULL
    saveRDS(result, file.path(stage, "aim1", name))
  }
  if (!all(file.copy(file.path(run_dir, files), file.path(stage, files)))) {
    stop("Could not copy the reviewed site outputs.", call. = FALSE)
  }
  if (notes_file %in% files) {
    notes_path <- file.path(stage, notes_file)
    notes <- sub("^Aim 1 daily-count files withheld from the Box return:.*$",
                 "Aim 1 daily-count files withheld from the Box return: yes", readLines(notes_path, warn = FALSE))
    writeLines(notes, notes_path)
  }
  if (!file.rename(stage, output_dir)) stop("Could not publish the model-only return: ", output_dir, call. = FALSE)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 3L || any(!nzchar(args)) || !grepl("^[A-Za-z0-9_-]+$", args[1L])) {
    stop("Usage: Rscript code/prepare_site_return.R SITE RUN_DIR OUTPUT_DIR", call. = FALSE)
  }
  prepare_site_return(args[2L], args[3L], args[1L])
  message("Model-only Aim 1 return ready for review: ", args[3L])
}
