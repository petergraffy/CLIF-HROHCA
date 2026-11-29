# Aggregate hospitalization characteristics using the same cohorts as the models.
aim2_table1 <- function(cohort, cox_data, vfd_data) {
  cohorts <- list(eligible_ohca = cohort, cox = cox_data, vfd = vfd_data)
  demographics <- function(d) {
    clean <- function(x) {
      x <- normalize_category(x)
      case_when(
        x %in% c("", "missing", "na", "n/a") ~ "Missing",
        x %in% c("unknown", "not reported", "not recorded", "not documented",
                 "declined", "declined response", "declined to answer", "decline to answer") ~ "Unknown",
        TRUE ~ x
      )
    }
    d |>
      transmute(
        sex = recode(clean(sex_category), male = "Male", m = "Male", female = "Female", f = "Female",
                     other = "Other"),
        race = case_when(
          is_black_race(race_category) ~ "Black or African American",
          TRUE ~ recode(clean(race_category), white = "White", caucasian = "White", asian = "Asian",
                        "american indian or alaska native" = "Other", "american indian" = "Other",
                        "alaska native" = "Other", "alaskan native" = "Other",
                        "native hawaiian or other pacific islander" = "Other", "native hawaiian" = "Other",
                        "pacific islander" = "Other", "other pacific islander" = "Other",
                        other = "Other", multiracial = "Other", mixed = "Other")),
        ethnicity = case_when(
          is_hispanic_ethnicity(ethnicity_category) ~ "Hispanic",
          is_non_hispanic_ethnicity(ethnicity_category) ~ "Non-Hispanic",
          TRUE ~ recode(clean(ethnicity_category), "nonhispanic" = "Non-Hispanic", other = "Other"))
      ) |>
      tidyr::pivot_longer(everything(), names_to = "characteristic", values_to = "category") |>
      count(characteristic, category, name = "n") |>
      tidyr::complete(characteristic = c("sex", "race", "ethnicity"),
                      category = union(category, c("Missing", "Unknown")), fill = list(n = 0L)) |>
      filter(n > 0L | category %in% c("Missing", "Unknown"))
  }
  discharge_outcomes <- function(d) {
    outcomes <- c("Hospital death", "Hospice", "Discharge home", "Acute-care transfer",
                  "Other live discharge", "No recorded exit through day 28",
                  "Unclassified exit or follow-up ended before day 28", "Invalid or missing follow-up")
    d |>
      transmute(category = case_when(
        !valid_followup ~ outcomes[8],
        event == "death" ~ outcomes[1],
        event == "hospice" ~ outcomes[2],
        event == "home_discharge" ~ outcomes[3],
        event == "other_live_discharge" & acute_transfer ~ outcomes[4],
        event == "other_live_discharge" ~ outcomes[5],
        time >= aim2_horizon ~ outcomes[6],
        TRUE ~ outcomes[7]
      )) |>
      count(category, name = "n") |>
      tidyr::complete(category = outcomes, fill = list(n = 0L))
  }

  summaries <- lapply(names(cohorts), function(cohort_name) {
    d <- cohorts[[cohort_name]]
    values <- list(age_at_admission = d$age_at_admission, charlson = d$charlson,
                   tmax_admission_c = d$tmax_admission_c, rmax_admission_pct = d$rmax_admission_pct,
                   pm25_admission_ug_m3 = d$pm25_admission_ug_m3,
                   tmax_preceding_c = d$tmax_mean_c, rmax_preceding_pct = d$rmax_mean_pct)
    exposure_variables <- setdiff(names(values), c("age_at_admission", "charlson"))
    numeric_summary <- bind_rows(lapply(names(values), function(characteristic) {
      x <- values[[characteristic]]
      observed <- x[is.finite(x)]
      quartiles <- if (length(observed)) quantile(observed, c(.25, .5, .75), names = FALSE) else rep(NA_real_, 3L)
      tibble(characteristic, n_observed = length(observed), n_missing = length(x) - length(observed),
             q1 = quartiles[1L], median = quartiles[2L], q3 = quartiles[3L])
    }))
    frequency <- bind_rows(lapply(names(values), function(characteristic) {
      x <- values[[characteristic]]
      x[!is.finite(x)] <- NA_real_
      if (characteristic == "age_at_admission") x <- floor(x)
      if (characteristic %in% exposure_variables) x <- round(x, 1)
      count(tibble(characteristic = rep(characteristic, length(x)), value = x), characteristic, value, name = "n")
    }))
    lapply(list(table1_demographics = demographics(d), table1_discharge_outcomes = discharge_outcomes(d),
                table1_distributions = frequency,
                table1_continuous_summary = numeric_summary),
           function(x) mutate(x, cohort = cohort_name, n_cohort = nrow(d), .before = 1))
  })
  setNames(lapply(names(summaries[[1L]]), function(file) bind_rows(lapply(summaries, "[[", file))),
           names(summaries[[1L]]))
}
