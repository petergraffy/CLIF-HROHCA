# Sourced by the shared cohort builder. Outputs are aggregate only.
aim2_horizon <- 28
aim2_temp_basis <- list(knots = c(10, 25), Boundary.knots = c(-40, 45))
aim2_reference_c <- 20
aim2_hot_temperatures <- 30:35
aim2_covid_era <- as.Date(c("2020-03-01", "2021-12-31"))
aim2_ed_pathways <- c("ed -> icu", "ed -> procedural -> icu")

aim2_charlson <- function(cohort, hospitalizations, diagnosis, diagnosis_source) {
  index <- transmute(cohort, index_id = hospitalization_id, patient_id, index_start = admission_dttm,
                     lookback = admission_dttm - 365 * 86400)
  prior <- hospitalizations |>
    transmute(dx_id = hospitalization_id, patient_id, prior_end = discharge_dttm) |>
    inner_join(index, by = join_by(patient_id, prior_end <= index_start, prior_end >= lookback),
               relationship = "many-to-many", na_matches = "never") |>
    filter(dx_id != index_id) |>
    distinct(index_id, dx_id)
  maps <- bind_rows(mutate(prior, is_index = FALSE),
                   transmute(index, index_id, dx_id = index_id, is_index = TRUE))
  codes <- transmute(diagnosis, dx_id = as.character(hospitalization_id),
                     code = norm_code(diagnosis_code),
                     version = infer_diagnosis_format(code, diagnosis_code_format),
                     poa = derive_poa_flag(diagnosis, diagnosis_source)) |>
    inner_join(maps, by = "dx_id", relationship = "many-to-many") |>
    filter(nzchar(code), !is_index | poa) |>
    distinct(index_id, code, version, is_index)
  weights <- c(mi = 1, chf = 1, pvd = 1, cevd = 1, dementia = 1, cpd = 1,
               rheumd = 1, pud = 1, mld = 1, diab = 1, diabwc = 2, hp = 2, rend = 2,
               canc = 2, msld = 3, metacanc = 6, aids = 6)
  domains <- list()
  for (version in c("9", "10")) {
    for (index_codes in c(FALSE, TRUE)) {
      subset <- filter(codes, str_detect(.data$version, .env$version), is_index == index_codes) |>
        # An ICD-10 label must not also match the ICD-9 branch.
        filter(if (.env$version == "9") !str_detect(.data$version, "10") else TRUE) |>
        select(id = index_id, code)
      if (!nrow(subset)) next
      flags <- comorbidity::comorbidity(subset, id = "id", code = "code",
                                        map = paste0("charlson_icd", version, "_quan"), assign0 = FALSE)
      if (index_codes) flags[c("mi", "cevd", "hp")] <- 0L
      domains[[length(domains) + 1L]] <- flags
    }
  }
  score <- tibble(hospitalization_id = character(), charlson = numeric())
  if (length(domains)) {
    flags <- bind_rows(domains) |>
      group_by(id) |>
      summarise(across(all_of(names(weights)), max), .groups = "drop")
    flags$diab[flags$diabwc == 1L] <- 0L
    flags$mld[flags$msld == 1L] <- 0L
    flags$canc[flags$metacanc == 1L] <- 0L
    score <- tibble(hospitalization_id = flags$id,
                    charlson = drop(as.matrix(flags[names(weights)]) %*% weights))
  }
  cohort |>
    left_join(score, by = "hospitalization_id") |>
    mutate(charlson = coalesce(charlson, 0),
           prior_admission_found = hospitalization_id %in% prior$index_id)
}

aim2_exposures <- function(cohort, root, include_table1 = FALSE) {
  counties <- unique(stats::na.omit(cohort$county_fips))
  read_county_weather <- function(file, column) {
    out <- open_dataset(file.path(root, "exposome", file)) |>
      filter(geoid %in% counties) |>
      select(geoid, date, all_of(column)) |>
      collect() |>
      rename(county_fips = geoid, exposure_date = date)
    stopifnot(!anyDuplicated(select(out, county_fips, exposure_date)))
    out
  }
  tmax <- read_county_weather("daymet_county_tmax_2018_2024_conus.parquet", "tmax_mean_c")
  rmax <- read_county_weather("daymet_county_rmax_2018_2024.parquet", "rmax_mean_pct")
  cohort <- cohort |>
    mutate(exposure_date = admission_date - 1L) |>
    left_join(tmax, by = c("county_fips", "exposure_date")) |>
    left_join(rmax, by = c("county_fips", "exposure_date"))
  if (!include_table1) return(cohort)

  years <- sort(unique(format(cohort$admission_date, "%Y")))
  pm_files <- file.path(root, "exposome", "lghap_pm25_county",
                        paste0("lghap_pm25_county_daily_", years, ".parquet"))
  pm <- open_dataset(pm_files, format = "parquet") |>
    filter(county_fips %in% counties) |>
    select(county_fips, date, pm25_ug_m3) |>
    collect() |>
    rename(admission_date = date, pm25_admission_ug_m3 = pm25_ug_m3)
  cohort |>
    left_join(rename(tmax, admission_date = exposure_date, tmax_admission_c = tmax_mean_c),
              by = c("county_fips", "admission_date"), relationship = "many-to-one") |>
    left_join(rename(rmax, admission_date = exposure_date, rmax_admission_pct = rmax_mean_pct),
              by = c("county_fips", "admission_date"), relationship = "many-to-one") |>
    left_join(pm, by = c("county_fips", "admission_date"), relationship = "many-to-one")
}

aim2_exits <- function(cohort, patient, adt) {
  death <- tibble(patient_id = as.character(patient$patient_id),
                  patient_death = if ("death_dttm" %in% names(patient))
                    as_utc_datetime(patient$death_dttm) else as_utc_datetime(rep(NA_character_, nrow(patient))))
  stopifnot(!anyDuplicated(death$patient_id))
  observed <- adt |>
    semi_join(cohort, by = "hospitalization_id") |>
    group_by(hospitalization_id) |>
    summarise(last_adt = as_utc_datetime(if (all(is.na(c(in_dttm, out_dttm)))) NA_real_ else
      max(as.numeric(c(in_dttm, out_dttm)), na.rm = TRUE)), .groups = "drop")
  cohort |>
    left_join(death, by = "patient_id", na_matches = "never") |>
    left_join(observed, by = "hospitalization_id") |>
    mutate(
      disposition = normalize_category(gsub("_", " ", discharge_category)),
      acute_transfer = disposition %in% c("acute care hospital", "other hospital"),
      ltach = disposition %in% c("long term care hospital (ltach)", "ltach"),
      outcome = case_when(
        str_detect(disposition, "expired|death|died|deceased") ~ "death",
        str_detect(disposition, "hospice") ~ "hospice",
        disposition %in% c("home", "home health") ~ "home_discharge",
        disposition %in% c("skilled nursing facility (snf)", "skilled nursing facility",
                           "acute inpatient rehab facility", "rehab", "long term care hospital (ltach)",
                           "ltach", "acute care hospital", "other hospital", "group home", "chemical dependency",
                           "against medical advice (ama)", "assisted living", "psychiatric hospital",
                           "psychiatric unit", "shelter", "jail", "alive", "discharged alive") ~ "other_live_discharge",
        TRUE ~ "unknown"
      ),
      validated_death = outcome == "death" & !is.na(patient_death) & patient_death >= first_icu_in &
        (is.na(discharge_dttm) | patient_death <= discharge_dttm),
      event_time = if_else(validated_death, patient_death, discharge_dttm),
      end_time = case_when(
        !is.na(event_time) ~ event_time,
        outcome == "unknown" ~ last_adt,
        TRUE ~ as_utc_datetime(NA_real_)
      ),
      follow_days = as.numeric(difftime(end_time, first_icu_in, units = "days")),
      valid_followup = !is.na(follow_days) & follow_days >= 0 & first_icu_in >= admission_dttm,
      time = if_else(valid_followup, pmin(pmax(follow_days, 1 / 1440), aim2_horizon), NA_real_),
      event = if_else(valid_followup & follow_days <= aim2_horizon & outcome != "unknown",
                      outcome, "censored")
    )
}

aim2_vfd <- function(cohort, respiratory, gap_hours = 6, start_day = 0) {
  support <- tibble(hospitalization_id = character(), n_support_records = integer(),
                    imv_hours = numeric(), last_support_imv = logical())
  if (isTRUE(nrow(respiratory) > 0L)) {
    support <- respiratory |>
      transmute(hospitalization_id = as.character(hospitalization_id),
                recorded = as_utc_datetime(recorded_dttm), device = normalize_category(device_category)) |>
      filter(!device %in% c("", "missing", "unknown"), !is.na(recorded)) |>
      inner_join(select(cohort, hospitalization_id, first_icu_in, end_time, valid_followup),
                 by = "hospitalization_id") |>
      filter(valid_followup) |>
      mutate(observed_end = pmin(end_time, first_icu_in + aim2_horizon * 86400),
             imv = device %in% c("imv", "vent", "invasive mechanical ventilation")) |>
      filter(recorded >= first_icu_in, recorded <= observed_end) |>
      group_by(hospitalization_id, recorded) |>
      summarise(imv = any(imv), observed_end = first(observed_end),
                start = first(first_icu_in) + start_day * 86400, .groups = "drop_last") |>
      arrange(recorded, .by_group = TRUE) |>
      mutate(interval_end = pmin(recorded + gap_hours * 3600, lead(recorded), observed_end, na.rm = TRUE)) |>
      filter(recorded >= start | interval_end > start) |>
      summarise(n_support_records = n(),
                imv_hours = sum(as.numeric(difftime(interval_end, pmax(recorded, start), units = "hours"))[imv]),
                last_support_imv = last(imv), .groups = "drop")
  }
  cohort |>
    left_join(support, by = "hospitalization_id") |>
    mutate(
      vfd_status = case_when(
        !valid_followup ~ "invalid_followup",
        event == "death" ~ "hospital_death_28d",
        follow_days < aim2_horizon & (acute_transfer | ltach) ~ "early_acute_transfer_or_ltach",
        follow_days < aim2_horizon & event == "hospice" ~ "early_hospice",
        follow_days < aim2_horizon & !event %in% aim2_live_exits ~ "incomplete_followup",
        is.na(n_support_records) ~ "no_observed_respiratory_support",
        follow_days < aim2_horizon & last_support_imv ~ "last_record_on_imv_before_live_discharge",
        TRUE ~ "vfd_observable_with_discharge_assumption"
      ),
      vfd = case_when(
        vfd_status == "hospital_death_28d" ~ 0,
        vfd_status == "vfd_observable_with_discharge_assumption" ~ pmax(0, aim2_horizon - start_day - imv_hours / 24),
        TRUE ~ NA_real_
      )
    )
}

aim2_temperature <- function(values) {
  basis <- do.call(splines::ns, c(list(x = values), aim2_temp_basis))
  as.data.frame(stats::setNames(as.data.frame(basis), paste0("temp_", seq_len(ncol(basis)))))
}

aim2_patient_cluster <- function(patient_id, hospitalization_id) {
  if_else(is.na(patient_id) | patient_id == "",
          paste0("index:", hospitalization_id), paste0("patient:", patient_id))
}

aim2_followup_data <- function(cohort) {
  cohort |>
    filter(valid_followup, is.finite(tmax_mean_c), is.finite(rmax_mean_pct)) |>
    mutate(model_patient = aim2_patient_cluster(patient_id, hospitalization_id))
}

aim2_model_data <- function(cohort) {
  d <- aim2_followup_data(cohort) |>
    mutate(
      sex = factor(case_when(normalize_category(sex_category) %in% c("male", "m") ~ "Male",
                             normalize_category(sex_category) %in% c("female", "f") ~ "Female",
                             TRUE ~ "Other or unknown")),
      race = factor(case_when(is_black_race(race_category) ~ "Black",
                              normalize_category(race_category) == "white" ~ "White",
                              normalize_category(race_category) %in% c("", "unknown") ~ "Unknown",
                              TRUE ~ "Other")),
      ethnicity = factor(case_when(normalize_category(ethnicity_category) == "hispanic" ~ "Hispanic",
                                   normalize_category(ethnicity_category) %in% c("non-hispanic", "non hispanic") ~ "Non-Hispanic",
                                   TRUE ~ "Unknown")),
      year = factor(format(admission_date, "%Y")),
      season_sin = sin(2 * pi * (lubridate::yday(admission_date) - 1) / 365.25),
      season_cos = cos(2 * pi * (lubridate::yday(admission_date) - 1) / 365.25)
    )
  if (!nrow(d)) stop("No eligible Aim 2 model rows")
  bind_cols(d, aim2_temperature(d$tmax_mean_c))
}

aim2_cause_specific <- function(d, endpoint, rhs, penalized = FALSE) {
  ridge <- survival::ridge
  exits <- if (endpoint == "death_or_hospice") c("death", "hospice") else endpoint
  d$target_event <- as.integer(d$event %in% exits)
  if (sum(d$target_event) < length(rhs) + 2L) stop("Too few events for prespecified covariates")
  form <- reformulate(rhs, response = "survival::Surv(time, target_event)")
  # coxph only supports patient-clustered variance for unpenalized models.
  fit <- survival::coxph(form, data = d, cluster = if (!penalized) model_patient,
                        robust = !penalized,
                        x = TRUE, model = TRUE, ties = "efron", singular.ok = FALSE)
  if (any(!is.finite(coef(fit)))) stop("Non-estimable Cox coefficients")
  list(fit = fit, n_events = sum(d$target_event))
}

aim2_contrast <- function(fit, covariance, n, events, endpoint, model, d, hot) {
  temps <- c(aim2_reference_c, hot)
  predicted_basis <- aim2_temperature(temps)
  b <- coef(fit)
  delta <- unlist(predicted_basis[2, ] - predicted_basis[1, ], use.names = TRUE)
  estimate <- sum(delta * b[names(delta)])
  temp_covariance <- covariance[names(delta), names(delta)]
  se <- sqrt(drop(t(delta) %*% temp_covariance %*% delta))
  temp_coefficients <- b[names(delta)]
  wald <- tryCatch(drop(crossprod(temp_coefficients, solve(temp_covariance, temp_coefficients))),
                   error = function(e) NA_real_)
  data.frame(model, endpoint, n, events, reference_c = temps[1], hot_c = temps[2],
             reference_support = sum(abs(d$tmax_mean_c - temps[1]) <= 1),
             hot_support = sum(abs(d$tmax_mean_c - temps[2]) <= 1),
             in_exposure_range = min(d$tmax_mean_c) <= temps[1] && max(d$tmax_mean_c) >= temps[2],
             log_ratio = estimate, se, ratio = exp(estimate),
             low = exp(estimate - 1.96 * se), high = exp(estimate + 1.96 * se),
             temperature_wald_p = pchisq(wald, df = length(delta), lower.tail = FALSE),
             formula = paste(deparse(formula(fit)), collapse = " "))
}

aim2_set_temperature <- function(d, temperature) {
  basis <- aim2_temperature(rep(temperature, nrow(d)))
  d[names(basis)] <- basis
  d
}

aim2_standardized_exits <- function(d, fits, endpoints) {
  hazards <- lapply(fits[endpoints], function(fit) survival::basehaz(fit, centered = TRUE))
  report_days <- 0:aim2_horizon
  times <- sort(unique(c(report_days, unlist(lapply(hazards, function(h) h$time[h$time <= aim2_horizon])))))
  baseline_steps <- vapply(hazards, function(h) {
    cumulative <- c(0, h$hazard)[1L + findInterval(times, h$time)]
    diff(c(0, cumulative))
  }, numeric(length(times)))
  bind_rows(lapply(c(aim2_reference_c, aim2_hot_temperatures), function(temp) {
    scenario <- aim2_set_temperature(d, temp)
    risk <- vapply(fits[endpoints], function(fit)
      predict(fit, newdata = scenario, type = "risk", reference = "sample"), numeric(nrow(d)))
    survival_prob <- rep(1, nrow(d))
    cif <- matrix(0, nrow(d), length(endpoints))
    probabilities <- matrix(NA_real_, length(report_days), length(endpoints) + 1L)
    for (time_index in seq_along(times)) {
      if (any(baseline_steps[time_index, ] > 0)) {
        increment <- sweep(risk, 2, baseline_steps[time_index, ], "*")
        total <- rowSums(increment)
        fail <- -expm1(-total)
        cif <- cif + increment * ifelse(total > 0, survival_prob * fail / total, 0)
        survival_prob <- survival_prob * exp(-total)
      }
      report_index <- match(times[time_index], report_days)
      if (!is.na(report_index)) probabilities[report_index, ] <- c(colMeans(cif), mean(survival_prob))
    }
    stopifnot(max(abs(rowSums(cif) + survival_prob - 1)) < 1e-8)
    support <- sum(abs(d$tmax_mean_c - temp) <= 1)
    bind_rows(lapply(seq_len(ncol(probabilities)), function(i) {
      data.frame(temperature_c = temp, endpoint = c(endpoints, "still_hospitalized")[[i]],
                 day = report_days, probability = probabilities[, i], n = nrow(d),
                 support_within_1c = support,
                 in_exposure_range = temp >= min(d$tmax_mean_c) && temp <= max(d$tmax_mean_c))
    }))
  }))
}

aim2_temperature_parameters <- function(fit, covariance, endpoint, n) {
  terms <- colnames(aim2_temperature(aim2_reference_c))
  tibble(endpoint, n, term = terms, coefficient = unname(coef(fit)[terms]),
         covariance_temp_1 = covariance[terms, terms[1]],
         covariance_temp_2 = covariance[terms, terms[2]],
         covariance_temp_3 = covariance[terms, terms[3]])
}

aim2_cox_covariates <- function(fits, d, method) {
  # Paired scenarios keep every other predictor fixed, including for ridge fits.
  template <- d[rep(1L, 2L), , drop = FALSE]
  rows <- list()
  add <- function(covariate, contrast, changes) {
    scenario <- template
    for (name in names(changes)) scenario[[name]] <- changes[[name]]
    rows[[length(rows) + 1L]] <<- list(covariate = covariate, contrast = contrast, scenario = scenario)
  }
  if (n_distinct(d$age_at_admission) > 1L)
    add("Age", "Per 10 years", list(age_at_admission = c(60, 70)))
  if (n_distinct(d$charlson) > 1L)
    add("Charlson score", "Per 1 point", list(charlson = c(0, 1)))
  if (min(d$rmax_mean_pct) <= 70 && max(d$rmax_mean_pct) >= 80)
    add("Maximum relative humidity", "80% vs 70%", list(rmax_mean_pct = c(70, 80)))
  season_days <- c("April 1" = 90, "July 1" = 181)
  for (season in names(season_days)) {
    angle <- 2 * pi * c(0, season_days[[season]]) / 365.25
    add("Season", paste(season, "vs January 1"), list(season_sin = sin(angle), season_cos = cos(angle)))
  }
  factors <- c(sex = "Sex", race = "Race", ethnicity = "Ethnicity", year = "Admission year")
  references <- c(sex = "Female", race = "White", ethnicity = "Non-Hispanic", year = "2018")
  for (name in names(factors)) {
    ref <- references[[name]]
    observed <- levels(droplevels(d[[name]]))
    if (!ref %in% observed) next
    for (value in setdiff(observed, ref)) {
      values <- factor(c(ref, value), levels = levels(d[[name]]))
      add(factors[[name]], paste(value, "vs", ref), setNames(list(values), name))
    }
  }
  scenarios <- bind_rows(lapply(rows, "[[", "scenario"))
  if (method == "ridge_demographic_nuisance") {
    terms <- intersect(c("sex", "race", "ethnicity"), aim2_adjustment(d))
    design <- model.matrix(reformulate(terms), scenarios)[, -1L, drop = FALSE]
    scenarios[paste0("demographic_", seq_len(ncol(design)))] <- as.data.frame(design)
  }
  template_output <- tibble(endpoint = character(), covariate = character(), contrast = character(),
                            log_ratio = double(), se = double(), n = integer(), method = character())
  bind_rows(template_output, lapply(names(fits), function(endpoint) {
    fit <- fits[[endpoint]]
    coefficients <- coef(fit)
    # Ridge coefficients and their corresponding design columns have different names.
    design <- model.matrix(fit, data = scenarios)[, colnames(fit$x), drop = FALSE]
    covariance <- vcov(fit)
    bind_rows(lapply(seq_along(rows), function(i) {
      delta <- design[2L * i, ] - design[2L * i - 1L, ]
      if (!any(delta != 0)) return(NULL)
      tibble(endpoint, covariate = rows[[i]]$covariate, contrast = rows[[i]]$contrast,
             log_ratio = sum(delta * coefficients), se = sqrt(drop(delta %*% covariance %*% delta)),
             n = fit$n, method)
    }))
  }))
}

aim2_vfd_estimates <- function(d, rhs) {
  fit <- glm(reformulate(rhs, response = "vfd"), data = d,
             family = quasipoisson(link = "log"), na.action = na.fail)
  if (!fit$converged || anyNA(coef(fit))) stop("VFD fit failed or contains aliased covariates")
  covariance <- sandwich::vcovCL(fit, cluster = d$model_patient)
  predict_mean <- function(temp) {
    design <- model.matrix(delete.response(terms(fit)), data = aim2_set_temperature(d, temp),
                           contrasts.arg = fit$contrasts, xlev = fit$xlevels)
    fitted_mean <- drop(exp(design %*% coef(fit)))
    list(mean = mean(fitted_mean), gradient = colMeans(design * fitted_mean))
  }
  reference <- predict_mean(aim2_reference_c)
  estimates <- bind_rows(lapply(aim2_hot_temperatures, function(hot) {
    result <- aim2_contrast(fit, covariance, nrow(d), sum(d$event == "death"),
                           "ventilator_free_days", "quasi_poisson", d, hot)
    prediction <- predict_mean(hot)
    difference <- prediction$mean - reference$mean
    slope <- prediction$gradient - reference$gradient
    diff_se <- sqrt(drop(t(slope) %*% covariance %*% slope))
    cbind(result, mean_20c = reference$mean, mean_hot = prediction$mean,
          difference_days = difference, difference_low = difference - 1.96 * diff_se,
          difference_high = difference + 1.96 * diff_se, difference_se = diff_se)
  }))
  attr(estimates, "temperature_parameters") <-
    aim2_temperature_parameters(fit, covariance, "ventilator_free_days", nrow(d))
  estimates
}

aim2_live_exits <- c("home_discharge", "other_live_discharge")
aim2_exit_endpoints <- c("death", "hospice", aim2_live_exits)

aim2_adjustment <- function(d) {
  baseline <- c("age_at_admission", "sex", "race", "ethnicity", "charlson", "year", "season_sin", "season_cos")
  kept <- baseline[vapply(select(d, all_of(baseline)), n_distinct, integer(1)) > 1L]
  c("temp_1", "temp_2", "temp_3", "splines::ns(rmax_mean_pct, df = 3)", kept)
}

aim2_exit_models <- function(d, model_terms, endpoints = c(aim2_exit_endpoints, "death_or_hospice"),
                             force_ridge = FALSE) {
  fit_exits <- function(data, terms, penalized = FALSE) {
    lapply(terms, function(rhs) {
      setNames(lapply(endpoints, function(endpoint)
        tryCatch(withCallingHandlers(aim2_cause_specific(data, endpoint, rhs, penalized),
                                     warning = function(w) stop(conditionMessage(w))), error = identity)), endpoints)
    })
  }
  unpenalized <- if (!force_ridge) fit_exits(d, model_terms)
  separation <- any(vapply(unlist(unpenalized, recursive = FALSE), function(x)
    inherits(x, "error") && grepl("coefficient may be infinite", conditionMessage(x), fixed = TRUE), logical(1)))
  demographic_terms <- intersect(c("sex", "race", "ethnicity"), model_terms[[1]])
  method <- "unpenalized"
  fits <- unpenalized
  if ((separation || force_ridge) && length(demographic_terms)) {
    # Use the same fallback across endpoints and matched model specifications.
    demographics <- model.matrix(reformulate(demographic_terms), data = d)[, -1L, drop = FALSE]
    colnames(demographics) <- paste0("demographic_", seq_len(ncol(demographics)))
    d <- bind_cols(d, as.data.frame(demographics))
    penalty <- paste0("ridge(", paste(colnames(demographics), collapse = ", "),
                      ", theta = 1, scale = FALSE)")
    fits <- fit_exits(d, lapply(model_terms, function(rhs) c(setdiff(rhs, demographic_terms), penalty)),
                      penalized = TRUE)
    method <- "ridge_demographic_nuisance"
  }
  if (is.null(fits)) fits <- fit_exits(d, model_terms)
  list(data = d, method = method, unpenalized = unpenalized, fits = fits)
}

aim2_fit_outcomes <- function(d, check_ph = TRUE) {
  endpoints <- aim2_exit_endpoints
  all_endpoints <- c(endpoints, "death_or_hospice")
  cox <- aim2_exit_models(d, list(primary = aim2_adjustment(d)))
  cox_method <- cox$method
  unpenalized <- cox$unpenalized$primary
  all_fits <- cox$fits$primary
  fits <- list()
  estimates <- list()
  status <- list()
  ph <- list()
  for (endpoint in all_endpoints) {
    outcome <- all_fits[[endpoint]]
    status[[endpoint]] <- tibble(
      endpoint, method = cox_method,
      unpenalized_status = if (inherits(unpenalized[[endpoint]], "error"))
        conditionMessage(unpenalized[[endpoint]]) else "ok",
      status = if (inherits(outcome, "error")) conditionMessage(outcome) else "ok"
    )
    if (inherits(outcome, "error")) next
    fits[[endpoint]] <- outcome$fit
    estimates[[endpoint]] <- bind_rows(lapply(aim2_hot_temperatures, function(hot) {
      cbind(aim2_contrast(outcome$fit, vcov(outcome$fit), nrow(d), outcome$n_events,
                          endpoint, "cause_specific_cox", d, hot), method = cox_method)
    }))
    diagnostics <- if (check_ph) tryCatch(survival::cox.zph(outcome$fit)$table, error = function(e) NULL)
    if (!is.null(diagnostics)) {
      valid <- is.finite(diagnostics[, "chisq"]) & diagnostics[, "chisq"] >= 0
      ph[[endpoint]] <- data.frame(
        endpoint, term = rownames(diagnostics), statistic = diagnostics[, "chisq"],
        df = diagnostics[, "df"], p_value = ifelse(valid, diagnostics[, "p"], NA_real_),
        status = ifelse(valid, "ok", "non_estimable"), row.names = NULL)
    }
  }

  d_vfd <- droplevels(filter(d, !is.na(vfd)))
  vfd <- tryCatch(aim2_vfd_estimates(d_vfd, aim2_adjustment(d_vfd)), error = identity)
  status$vfd <- tibble(endpoint = "ventilator_free_days", method = "quasi_poisson",
                       status = if (inherits(vfd, "error")) conditionMessage(vfd) else "ok")
  if (!inherits(vfd, "error")) estimates$vfd <- vfd

  parameters <- lapply(names(fits), function(endpoint)
    aim2_temperature_parameters(fits[[endpoint]], vcov(fits[[endpoint]]), endpoint, nrow(d)))
  list(estimates = bind_rows(estimates), status = bind_rows(status), fits = fits,
       cox = cox, vfd_data = d_vfd, ph = bind_rows(ph),
       temperature_parameters = bind_rows(parameters, attr(vfd, "temperature_parameters")))
}

aim2_covid_sensitivity <- function(d) {
  stopifnot(!anyNA(d$admission_date))
  in_era <- between(d$admission_date, aim2_covid_era[1], aim2_covid_era[2])
  retained <- droplevels(d[!in_era, , drop = FALSE])
  fit <- aim2_fit_outcomes(retained, check_ph = FALSE)
  audit <- tibble(
    excluded_start = aim2_covid_era[1], excluded_end = aim2_covid_era[2],
    primary_cox_n = nrow(d), excluded_cox_n = sum(in_era),
    before_era_cox_n = sum(d$admission_date < aim2_covid_era[1]),
    after_era_cox_n = sum(d$admission_date > aim2_covid_era[2]),
    retained_cox_n = nrow(retained), primary_vfd_n = sum(!is.na(d$vfd)),
    excluded_vfd_n = sum(in_era & !is.na(d$vfd)), retained_vfd_n = nrow(fit$vfd_data),
    retained_deaths = sum(retained$event == "death"),
    retained_hospice = sum(retained$event == "hospice"),
    retained_home_discharge = sum(retained$event == "home_discharge"),
    retained_live_discharge = sum(retained$event %in% aim2_live_exits)
  )
  list(covid_era_estimates = fit$estimates, covid_era_model_status = fit$status,
       covid_era_coverage = audit)
}

aim2_ed_sensitivity <- function(d) {
  ed <- droplevels(filter(d, care_pathway_to_icu %in% aim2_ed_pathways))
  fit <- aim2_fit_outcomes(ed, check_ph = FALSE)
  coverage <- tibble(primary_cox_n = nrow(d), ed_cox_n = nrow(ed),
                     primary_vfd_n = sum(!is.na(d$vfd)), ed_vfd_n = nrow(fit$vfd_data),
                     ed_deaths = sum(ed$event == "death"), ed_hospice = sum(ed$event == "hospice"),
                     ed_home_discharge = sum(ed$event == "home_discharge"),
                     ed_live_discharge = sum(ed$event %in% aim2_live_exits))
  list(ed_pathway_estimates = fit$estimates, ed_pathway_model_status = fit$status,
       ed_pathway_coverage = coverage)
}

aim2_cohort_flow <- function(cohort, d, d_vfd) {
  stages <- list(eligible_ohca = cohort, hospital_county_assigned = filter(cohort, !is.na(county_fips)),
                 county_and_valid_followup = filter(cohort, !is.na(county_fips), valid_followup),
                 cox = d, vfd = d_vfd)
  bind_rows(lapply(names(stages), function(stage) {
    x <- stages[[stage]]
    known <- !is.na(x$patient_id) & nzchar(x$patient_id)
    patients <- n_distinct(x$patient_id[known])
    missing <- function(x) normalize_category(x) %in% c("", "unknown", "missing", "not recorded")
    tibble(stage, n_hospitalizations = nrow(x), n_unique_patients = patients,
           n_repeat_hospitalizations = sum(known) - patients, n_missing_patient_id = sum(!known),
           n_single_county_fallback = sum(x$fallback, na.rm = TRUE),
           n_ambiguous_first_icu_hospital = sum(x$ambiguous, na.rm = TRUE),
           n_with_multiple_adt_icu_segments = sum(x$n_icu_segments > 1, na.rm = TRUE),
           n_icu_entry_0_to_lt_24h = sum(x$hours_admission_to_icu >= 0 & x$hours_admission_to_icu < 24, na.rm = TRUE),
           n_acute_transfer_out_28d = sum(x$event %in% aim2_live_exits & x$acute_transfer),
           n_missing_sex = sum(missing(x$sex_category)), n_missing_race = sum(missing(x$race_category)),
           n_missing_ethnicity = sum(missing(x$ethnicity_category)))
  }))
}

aim2_aalen_johansen <- function(d) {
  d$aj_event <- factor(d$event, levels = c("censored", aim2_exit_endpoints))
  fit <- survival::survfit(survival::Surv(time, aj_event) ~ 1, data = d,
                           id = hospitalization_id, cluster = model_patient, robust = TRUE)
  pred <- summary(fit, times = 0:aim2_horizon, extend = TRUE)
  bind_rows(lapply(seq_along(fit$states), function(i) {
    tibble(day = pred$time, endpoint = fit$states[[i]], probability = pred$pstate[, i],
           se = pred$std.err[, i], at_risk = pred$n.risk[, 1], n = nrow(d))
  }))
}

aim2_observed_cif <- function(d) {
  if (!nrow(d)) stop("No eligible Aim 2 follow-up")
  thresholds <- c(aim2_reference_c, aim2_hot_temperatures)
  by_threshold <- bind_rows(lapply(thresholds, function(temp) {
    group <- filter(d, tmax_mean_c >= temp)
    if (!nrow(group)) return(NULL)
    mutate(aim2_aalen_johansen(group), threshold_c = temp)
  }))
  list(aalen_johansen = aim2_aalen_johansen(d),
       aalen_johansen_temperature_threshold = by_threshold)
}

run_aim2_aj_site <- function(output_dir, cohort, patient, adt, root, site) {
  d <- cohort |>
    aim2_exposures(root) |>
    aim2_exits(patient, adt) |>
    aim2_followup_data()
  aim2_write_site_tables(aim2_observed_cif(d), output_dir, site)
}

run_aim2_cox_site <- function(output_dir, cohort, hospitalizations, patient, diagnosis, adt,
                              diagnosis_source, root, site) {
  d <- cohort |>
    aim2_charlson(hospitalizations, diagnosis, diagnosis_source) |>
    aim2_exposures(root) |>
    aim2_exits(patient, adt) |>
    aim2_model_data()
  cox <- aim2_exit_models(d, list(primary = aim2_adjustment(d)))
  outcomes <- Filter(function(result) !inherits(result, "error"), cox$fits$primary)
  if (!length(outcomes)) stop("No primary Cox models could be fitted")
  fits <- lapply(outcomes, "[[", "fit")
  aim2_write_site_tables(list(cox_covariate_estimates = aim2_cox_covariates(fits, cox$data, cox$method)),
                         output_dir, site)
}

aim2_write_site_tables <- function(tables, output_dir, site) {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  for (name in names(tables)) {
    table <- tables[[name]]
    table$site <- rep(site, nrow(table))
    readr::write_csv(table, file.path(output_dir, paste0(name, ".csv")))
  }
}

run_aim2_site <- function(output_dir, cohort, hospitalizations, patient, diagnosis, adt,
                          diagnosis_source, tables_path, file_type, root, site) {
  for (package in c("comorbidity", "survival", "sandwich")) {
    if (!requireNamespace(package, quietly = TRUE)) stop("Install the Aim 2 dependency ", package)
  }
  stopifnot(!anyDuplicated(cohort$hospitalization_id))
  cohort <- aim2_charlson(cohort, hospitalizations, diagnosis, diagnosis_source) |>
    aim2_exposures(root, include_table1 = TRUE) |>
    aim2_exits(patient, adt)
  respiratory <- read_clif_table(tables_path, file_type, "respiratory_support",
                                  columns = c("hospitalization_id", "recorded_dttm", "device_category"),
                                  required = FALSE)
  if (inherits(respiratory, "ArrowTabular")) respiratory <- as.data.frame(respiratory)
  if (!is.null(respiratory) && !is.data.frame(respiratory)) {
    warning("Could not use clif_respiratory_support as a table (returned ",
            paste(class(respiratory), collapse = "/"), "). Continuing with respiratory support unavailable.",
            call. = FALSE, immediate. = TRUE)
    respiratory <- NULL
  }
  cohort <- aim2_vfd(cohort, respiratory)
  d <- aim2_model_data(cohort)
  endpoints <- aim2_exit_endpoints
  primary <- aim2_fit_outcomes(d)
  d_vfd <- primary$vfd_data
  fits <- primary$fits
  incidence <- data.frame()
  if (all(endpoints %in% names(fits))) {
    incidence <- aim2_standardized_exits(primary$cox$data, fits, endpoints)
  }
  audit <- cohort |>
    summarise(eligible_ohca = n(), valid_followup = sum(valid_followup),
              missing_temperature_or_humidity = sum(!is.finite(tmax_mean_c) | !is.finite(rmax_mean_pct)),
              model_cohort = nrow(d), vfd_cohort = nrow(d_vfd),
              hospital_deaths_28d = sum(d$event == "death"), hospice_28d = sum(d$event == "hospice"),
              home_discharge_28d = sum(d$event == "home_discharge"),
              other_live_discharge_28d = sum(d$event == "other_live_discharge"),
              live_discharge_28d = sum(d$event %in% aim2_live_exits),
              acute_transfer_28d = sum(d$event %in% aim2_live_exits & d$acute_transfer),
              censored_before_28d = sum(d$event == "censored" & d$time < aim2_horizon),
              prior_admission_found = sum(d$prior_admission_found),
              vfd_deaths_zero = sum(d_vfd$event == "death"),
              vfd_mean = mean(d_vfd$vfd), mean_imv_days_measured = mean(d_vfd$imv_hours / 24, na.rm = TRUE))
  tables <- list(estimates = primary$estimates, model_status = primary$status,
                 cox_covariate_estimates = aim2_cox_covariates(fits, primary$cox$data, primary$cox$method),
                 coverage = audit, vfd_status = count(cohort, vfd_status, name = "n"),
                 proportional_hazards = primary$ph, standardized_cif = incidence,
                 standardized_day28 = if (nrow(incidence)) filter(incidence, day == aim2_horizon) else incidence)
  tables <- c(tables, aim2_table1(cohort, d, d_vfd), aim2_observed_cif(d), list(cohort_flow = aim2_cohort_flow(cohort, d, d_vfd),
                           temperature_parameters = primary$temperature_parameters),
              aim2_cif_uncertainty(d, primary, incidence), aim2_ed_sensitivity(d),
              aim2_covid_sensitivity(d), aim2_run_sofa_landmark(d, respiratory, tables_path, file_type))
  aim2_write_site_tables(tables, output_dir, site)
  writeLines(c("Time origin: first ICU admission; horizon: 28 days; all events are from the index hospital stay.",
               "Exposure: preceding-day first-ICU hospital-county Tmax and maximum relative humidity.",
               "Four competing exits: hospital death, hospice (including home hospice), discharge home (including home health), and other known live discharge.",
               paste("Diagnosis table:", diagnosis_source),
               paste("Model adjustment:", paste(aim2_adjustment(d), collapse = " + ")),
               paste("Cox method:", primary$cox$method),
               "Cox standard errors use patient-clustered variance for unpenalized fits and model-based variance for ridge fits.",
               "VFD: zero for index-stay death by day 28; otherwise 28 minus documented cumulative IMV days.",
               "Six-hour respiratory carry-forward, clipped at the next documentation, observed end, and day 28.",
               "Early eligible live discharges are assumed alive and free from IMV to day 28.",
               "Unadjusted Aalen-Johansen: daily overall and at observed preceding-day Tmax thresholds of 20 and 30-35 C; patient-clustered standard errors.",
               "CIF uncertainty: within-site patient-cluster bootstrap; paired day-28 risk differences on the same refit.",
               "Stricter OHCA sensitivity: require an ED-to-ICU or ED-to-procedural-to-ICU pathway.",
               "Temperature coefficient order: common natural spline with knots 10 and 25 C and boundaries -40 and 45 C.",
               "Prehospital prognostic data were unavailable for adjustment.",
               sprintf("COVID-era sensitivity excludes hospital admissions from %s through %s, inclusive, using the REFER study dates.",
                       aim2_covid_era[1], aim2_covid_era[2]),
               aim2_sofa_specification,
               capture.output(sessionInfo())), file.path(output_dir, "specification.txt"))
}
