#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 1L || (length(args) && !nzchar(args[[1L]]))) {
  stop("Usage: Rscript code/run_site_analysis.R [OUTPUT_DIR]", call. = FALSE)
}
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
root <- dirname(dirname(normalizePath(script)))
source(file.path(root, "code", "00_project_functions.R"))
source(file.path(root, "code", "prepare_site_return.R"))
ensure_user_library(root)

run_step <- function(script_name, ...) {
  executable <- file.path(R.home(), "bin", if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
  arguments <- shQuote(c(file.path(root, "code", script_name), ...))
  status <- system2(executable, arguments)
  if (status != 0L) stop(script_name, " failed (exit ", status, ").", call. = FALSE)
}

restore_coverage <- function(previous_path, new_path) {
  if (!file.exists(previous_path)) return(invisible(NULL))
  read_calendar <- function(path) {
    readr::read_csv(path, col_types = readr::cols(.default = readr::col_character()),
                    show_col_types = FALSE)
  }
  previous <- read_calendar(previous_path)
  current <- read_calendar(new_path)
  keys <- c("site_name", "county_fips", "admission_date")
  if (!all(c(keys, "site_status") %in% names(previous))) {
    stop("The existing coverage CSV is missing a required column.", call. = FALSE)
  }
  status <- trimws(tolower(previous$site_status))
  allowed <- c("", "unknown", "reporting", "incomplete", "not_reporting", "inactive")
  if (any(!is.na(status) & !status %in% allowed) || anyNA(previous[keys]) ||
      anyDuplicated(previous[keys]) || nrow(previous) != nrow(current) ||
      nrow(dplyr::anti_join(previous, current, by = keys))) {
    stop("The existing coverage calendar does not match this run or contains an invalid status. ",
         "Review it or move the previous return folder aside before rerunning.", call. = FALSE)
  }
  previous$site_status <- status
  current <- dplyr::left_join(current[, setdiff(names(current), "site_status")],
                              previous[, c(keys, "site_status")], by = keys)
  readr::write_csv(current, new_path)
  message("Reused the reviewed site_status column from ", previous_path)
}

config <- load_project_config(root)
config$site_name <- trimws(Sys.getenv("CLIF_SITE_NAME", unset = config$site_name %||% ""))
invisible(resolve_tables_path(config))
invisible(resolve_file_type(config))
run_step("00_install_or_restore_packages.R", "--aim1-models")
validate_site_name(config, root)
site <- config$site_name
Sys.setenv(CLIF_SITE_NAME = site)
Sys.unsetenv(c("AIM1_PM25_CSV", "AIM1_LGHAP_DIR", "AIM1_HISTORICAL_DIR"))

output <- if (length(args)) args[[1L]] else file.path(root, "output", "final", "site_rerun", site)
if (basename(output) %in% c(".", "..", "")) stop("Use a named output directory.", call. = FALSE)
dir.create(dirname(output), recursive = TRUE, showWarnings = FALSE)
output <- file.path(normalizePath(dirname(output), mustWork = TRUE), basename(output))
count_file <- file.path("aim1", paste0(site, "_county_day.csv"))
coverage_file <- paste0(count_file, ".coverage.csv")
if (file.exists(output) && !file.exists(file.path(output, coverage_file))) {
  stop("The output path already exists and is not a return folder for ", site, ": ", output, call. = FALSE)
}

stage <- tempfile(pattern = paste0(".", site, "-running-"), tmpdir = dirname(output))
dir.create(stage)
message("Preparing both aim exports in ", stage)
run_step("01_build_ohca_cohort.R", "--site-export", stage)
restore_coverage(file.path(output, coverage_file), file.path(stage, coverage_file))

for (hot in 30:35) {
  message("Fitting Aim 1 at ", hot, " C")
  Sys.setenv(AIM1_HOT_C = hot)
  run_step("run_aim1.R", "--site-results",
           file.path(stage, "aim1", sprintf("%s_aim1_%dc.rds", site, hot)),
           file.path(stage, count_file))
}

revision <- if (nzchar(Sys.which("git")))
  suppressWarnings(system2("git", c("-C", shQuote(root), "rev-parse", "HEAD"), stdout = TRUE, stderr = FALSE))
if (length(revision) != 1L) revision <- "[record the study release revision]"
writeLines(c(paste("Site:", site), paste("Git revision:", revision), paste("Run date:", Sys.Date()),
             "CLIF version and extract date/version: [complete]",
             "Facility and county review, reporting gaps, and inputs or fits unavailable: [complete]",
             "Aim 1 daily-count files withheld from the Box return: yes"),
           file.path(stage, paste0(site, "_rerun_notes.txt")))
prepare_site_return(stage, file.path(stage, "box_return", site), site)

previous <- NULL
if (dir.exists(output)) {
  previous <- tempfile(pattern = paste0(".", site, "-previous-"), tmpdir = dirname(output))
  if (!file.rename(output, previous)) stop("Could not preserve the previous return folder.", call. = FALSE)
}
if (!file.rename(stage, output)) {
  if (!is.null(previous) && !file.rename(previous, output)) {
    message("The previous return is preserved at ", previous)
  }
  stop("Could not publish the completed return. It is available at ", stage, call. = FALSE)
}
if (!is.null(previous)) message("Previous output preserved at ", previous)
message("Both aims complete. Review and upload only: ", file.path(output, "box_return", site))
