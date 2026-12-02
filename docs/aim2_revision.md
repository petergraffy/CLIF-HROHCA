# Aim 2 manuscript revision and site returns

## Main manuscript figures

1. **Figure 1. CLIF study sites and county-level exposures.** Four CONUS panels show study sites, mean daily maximum temperature, mean daily maximum relative humidity, and mean daily PM₂.₅ for 2018–2024.
2. **Figure 2. Temperature and OHCA ICU admissions.** Primary admission-count DLNM with county-day and OHCA admission-day temperature densities.
3. **Figure 3. Unadjusted 28-day hospital outcomes.** Aalen–Johansen curves for hospital death, hospice, and discharge home by cumulative temperature threshold, with observed numbers at risk.
4. **Figure 4. Adjusted cause-specific Cox estimates.** Site and pooled hazard ratios for the same outcomes at 30°C versus 20°C.

## Main tables and supplement

### Main tables

1. **Table 1. Cohort characteristics and analysis denominators.** Show characteristics for the eligible OHCA cohort and, in a separate block, the numbers contributing to Aim 1, the Aim 2 Cox models, and the VFD analysis. Include age, sex, race, ethnicity, Charlson, and missingness. Use the same frozen cohort for the descriptive rows. The flow and model denominators are available. The Aim 2 site export includes age and Charlson distributions, demographic counts with missing and unknown shown separately, 28-day index-hospital dispositions, and county weather and PM₂.₅ summaries. The Table 1 race classification includes American Indian or Alaska Native and Native Hawaiian or Other Pacific Islander in Other. Keep the detailed site-by-site breakdown in the supplement.
2. **Table 2. Main associations at 30°C versus 20°C.** Use separate Aim 1 and Aim 2 blocks. Report the primary cumulative OHCA count ratio for lag days 0–5, adjusted cause-specific hazard ratios and day-28 risk differences for hospital death, hospice, and home discharge, and the adjusted difference in mean ventilator-free days. Include 95% intervals, contributing sites, and model denominators. Pilot source estimates are available. Assemble and check the final table after the rerun.

### Supplemental figures

1. **Figure S1. Cohort flow.** Pilot mockup available. Regenerate from reconciled site returns.
2. **Figure S2. All-ICU and OHCA-offset associations.** Two-panel pilot figure available.
3. **Figure S3. Aim 1 subgroup interactions.** Pilot forest plot available for age, sex, and race, with count and subgroup-specific offset models.
4. **Figure S4. Lag profiles.** Pilot lag-specific and cumulative plots available.
5. **Figure S5. Reference-temperature sensitivity.** Pilot plot available for 15–25°C reference temperatures.
6. **Figure S6. Adjusted cumulative incidence.** Unified pilot figure available, with site contributions by temperature and observed numbers at risk.

### Supplemental tables and methods

- **Cohort and exposure coverage.** Use the flow, reporting calendars, first-ICU county mappings, transfer counts, repeat hospitalizations, and missing weather records. Assemble one reconciled table from the returns.
- **Aim 1 results.** Tabulate site-specific and pooled estimates through 35°C, temperature support, PM₂.₅ adjustment on matched days, alternate lag windows, calendar specifications, stricter OHCA, and other prespecified sensitivities. Summarize within-group associations and direct interactions with subgroup denominators. The pilot outputs provide the inputs.
- **Aim 2 results.** Tabulate supported hot contrasts, cause-specific hazard ratios, day-28 risk differences, VFD contrasts, and observed outcomes including other live exits. Include the site-level and pooled joint temperature tests and the model and bootstrap diagnostics. The pilot exports provide estimates, fit status, and denominators.
- **Aim 2 sensitivities.** Summarize ED-pathway, COVID-era exclusion, death or hospice, and SOFA landmark results. Include the all-eligible and paired complete-SOFA denominators, and domain coverage by site. The pilot outputs provide the inputs.
- **Supplemental methods.** Document cohort and disposition definitions, county linkage, exposure timing, model formulas, pooling and uncertainty, package versions, and the exact code and aggregate-output release. Assemble these from the analysis specifications and the reconciled returns.

Request the Table 1 characteristics files with the Aim 2 site returns and confirm each site will return its Aim 1 reporting coverage calendar. The historical characteristics table supplies a layout. Final summaries should be generated from the revised cohort alongside the revised flow.

## Replacement methods

Among adults with probable out-of-hospital cardiac arrest who reached intensive care, we estimated associations between preceding-day ambient temperature and outcomes through day 28 after first ICU admission. We assigned maximum temperature and maximum relative humidity using the county of the first ICU hospital. The main contrast was 30°C versus 20°C. We also evaluated 31–35°C against 20°C where the sites contributed data near both temperatures.

We fit separate cause-specific Cox models for death, hospice, discharge home, and other known live discharge, with the other index hospital exits treated as competing events. The home category included home health. Home hospice was classified as hospice. An acute-care transfer counted as another live discharge from the index hospital. We censored at day 28 or at the end of available follow-up when the exit status was unknown. Each hospitalization entered once, at first ICU admission. Unpenalized Cox fits used patient-clustered standard errors to account for repeated hospitalizations. When separation required ridge penalization of the demographic covariates, hazard ratio intervals used model-based standard errors. We evaluated death or hospice as a composite sensitivity. Combining the four exit-specific hazards, we standardized cumulative incidence over the observed covariate distribution at each site. The curves display death, hospice, and home discharge. For each plotted temperature, we averaged site probabilities using cohort-size weights among the sites supporting that temperature. For numerical contrasts, we used the same sites and weights at each hot temperature and its 20°C reference. We obtained pointwise 95% intervals from site-level patient-cluster bootstrap standard errors. Within each bootstrap sample, we calculated the day-28 risk difference using the paired predicted risks. The plots report observed numbers at risk. We also estimated unadjusted Aalen–Johansen curves by site for hospitalizations with preceding-day maximum temperature at or above thresholds of 20°C and 30–35°C. We averaged site estimates using the number of hospitalizations meeting each threshold as weights among sites contributing at least 10 qualifying hospitalizations.

We used quasi-Poisson regression to estimate the ratio and standardized difference in mean ventilator-free days. In-hospital death by day 28 was assigned zero ventilator-free days. For patients with sufficient follow-up, we subtracted cumulative documented invasive mechanical ventilation time from 28 days. For eligible patients discharged alive, we assumed survival without invasive ventilation through day 28 after discharge. We applied prespecified exclusions for incomplete respiratory follow-up, including early transfer to another acute-care hospital or a long-term acute-care hospital.

Models adjusted for age, sex, race, ethnicity, age-free Charlson comorbidity score, calendar year, a seasonal sine and cosine pair, and maximum relative humidity modeled with a natural spline. We used common temperature spline knots at 10°C and 25°C with boundaries at −40°C and 45°C. We compared results after restricting to admissions with a documented ED-to-ICU pathway, with or without an intervening procedure, and after excluding admissions from March 1, 2020 through December 31, 2021. In a separate landmark sensitivity, we used physiology measured during the first 24 hours and compared models with and without SOFA on the same patients with all six domains observed. Follow-up in that sensitivity began at hour 24 and ended at the usual day-28 horizon.

## Replacement limitations

The outcome analysis estimates associations among patients who survived to ICU admission. Resuscitation, transport, and admission can affect who enters the cohort. Prehospital prognostic data were unavailable, so we could not adjust for factors such as initial rhythm or time to return of spontaneous circulation. First-day physiology and treatment can be downstream of temperature exposure. The SOFA sensitivity also conditions on availability of all six domains and continued observation at hour 24. Hospital discharge and transfer end observed index-hospital follow-up. We assumed eligible live discharges were alive and free from invasive ventilation for the remaining VFD observation period.

## Draft response to Reviewer 2

- **Major comment 1.** We defined the admission and outcome cohorts separately. Admission eligibility is determined before outcomes are evaluated. We regenerated the cohort flow from one code release and will report site contributions, the numbers of hospitalizations and patients, repeat admissions, multiple ICU segments, and transfers using the paired site returns.
- **Major comment 4.** We retained a probable OHCA definition based on present-on-admission diagnosis and care pathway, and assessed a stricter ED-pathway definition. ED routing supports the clinical phenotype but cannot establish where the arrest occurred. We clarified that the outcome analysis is conditional on reaching the ICU.
- **Major comment 7.** We replaced the 72-hour multinomial phenotypes and extubation analysis with index-hospital competing events and 28-day ventilator-free days. We will remove the corresponding superseded figures, tables, ventilation-duration restriction, and 72-hour SOFA summaries. The revised methods define time origin, event classification, censoring, discharge assumptions, standardization, pooling, observed risk counts, and uncertainty.
- **Major comment 8.** We added calendar-year and seasonal adjustment, a COVID-era exclusion, and a measured-severity landmark sensitivity. The revised results will report joint temperature tests, adjusted effect estimates, and 95% intervals. The interpretation will describe the precision of the estimates and remaining confounding and selection.

## Complete after site returns

Run the cohort reconciliation for Aim 1 and Aim 2 using returns from the same pinned revision. Resolve any cross-aim count differences before updating the abstract, tables, flow diagram, and Results, including the previous 97.1% ICU-entry statement. Review the per-site fit and bootstrap status before filling in risk contrasts and intervals. Report site and cohort contributions for each estimate, along with the exact code revision and R package versions. Remove the superseded 72-hour results wherever they appear and update table and figure references.
