# The a087147 runner and the validator-only update use the same model code.
aim1_signatures_compatible <- function(returned, expected, site, geography, root) {
  if (identical(returned, expected)) return(TRUE)
  if (!identical(names(returned$files), names(expected$files))) return(FALSE)

  runner <- "code/run_aim1.R"
  crosswalk <- "reference/clif_hospital_geography.csv"
  previous_runner <- "550e50bd63943cbee72401739c2a5a0b"
  compatible_runner <- "29dd6d3dd6f5018b6eb7cf7509df4f4a"
  previous_crosswalk <- "958a557c95aeded95971df7c691da30f"
  if (identical(returned$files[[runner]], previous_runner) &&
      identical(expected$files[[runner]], compatible_runner)) {
    returned$files[[runner]] <- compatible_runner
  }
  # Only --aim2-cox-export was added to the shared cohort builder.
  cohort <- "code/01_build_ohca_cohort.R"
  if (identical(returned$files[[cohort]], "da22f96509985b4a72f44d69268e4774") &&
      identical(expected$files[[cohort]], "591ef1148f2450f6a212e0c7caf3ea84")) {
    returned$files[[cohort]] <- expected$files[[cohort]]
  }
  if (identical(returned, expected)) return(TRUE)

  returned_crosswalk <- returned$files[[crosswalk]]
  returned$files[[crosswalk]] <- expected$files[[crosswalk]]
  if (!identical(returned, expected)) return(FALSE)

  if (identical(returned_crosswalk, previous_crosswalk)) {
    if (!nzchar(Sys.which("git"))) return(FALSE)
    previous <- suppressWarnings(system2("git", c("-C", shQuote(root), "show",
      paste0("c89eff7adf2d7e0e56f7ccb4bebf85d88296f4c7:", crosswalk)), stdout = TRUE, stderr = FALSE))
    if (!is.null(attr(previous, "status")) || !length(previous)) return(FALSE)
    site_crosswalk <- read.csv(text = paste(previous, collapse = "\n"), colClasses = "character")
  } else {
    path <- Sys.getenv("AIM1_RETURN_CROSSWALK")
    if (!nzchar(path) || !file.exists(path) ||
        !identical(aim1_input_hashes(path)[[1L]], returned_crosswalk)) return(FALSE)
    site_crosswalk <- read.csv(path, colClasses = "character")
  }

  mapping_fields <- c("site_name", "hospital_id", "hospital_number", "hospital_county_fips")
  if (!all(mapping_fields %in% names(site_crosswalk))) return(FALSE)
  site_mapping <- function(x) {
    rows <- x[trimws(x$site_name) %in% site, , drop = FALSE]
    ids <- tolower(normalize_hospital_id(rows$hospital_id))
    order <- order(ids)
    list(id = ids[order],
         number = sub("[.]0+$", "", normalize_hospital_id(rows$hospital_number))[order],
         county = normalize_county_fips(rows$hospital_county_fips)[order])
  }
  identical(site_mapping(site_crosswalk), site_mapping(geography))
}
