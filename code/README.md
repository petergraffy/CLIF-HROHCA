# Code Workflow

For the manuscript revision, follow the [site rerun instructions](../docs/site_rerun_instructions.md) for setup, commands, and the complete return checklist.

The site-facing workflow is R-only and uses numbered scripts in this folder.

Top-level scripts in `code/` are the site-running workflow. Current coordinating-center pooling, manuscript figures, and other post-processing helpers live in `code/post_processing/`.

For the original 72-hour analysis, run:

Windows PowerShell:

```powershell
Rscript code\run_site_analysis.R
```

macOS/Linux:

```bash
Rscript code/run_site_analysis.R
```

The numbered scripts can also be run one at a time for debugging.

For example, to install packages only:

Windows PowerShell:

```powershell
Rscript code\00_install_or_restore_packages.R
```

macOS/Linux:

```bash
Rscript code/00_install_or_restore_packages.R
```

## Aim 2 hospital outcomes site rerun

Run the shared cohort builder in Aim 2 mode with the usual site R
dependencies plus `comorbidity` and `sandwich`. The coordinator also needs
`metafor`. Run both aims against the same CLIF extract and pinned repository
revision, and record the revision with `git rev-parse HEAD`. Return the entire
Aim 2 output directory, including `specification.txt`, with the Aim 1 site
files. The site specification records the R session and package versions.

```bash
Rscript code/01_build_ohca_cohort.R --aim2-export output/final/aim2/SITE
Rscript code/post_processing/pool_aim2.R output/final/aim2/pooled output/final/aim2/SITE1 output/final/aim2/SITE2
```

- **Population and time.** Start at first ICU entry among eligible probable
  OHCA hospitalizations and follow the index hospital stay through day 28.
  Death uses a timestamp validated against the index stay where possible and
  the discharge time for recorded hospital deaths otherwise. Death, hospice,
  discharge home (including home health), and other known live discharge
  compete with one another. Home hospice is classified as hospice.
  Acute-care transfers are other live discharges and counted in the audit.
- **Table 1 characteristics.** Return the four `table1_*.csv` files with
  the Aim 2 outputs. They summarize the eligible OHCA, Cox, and VFD cohorts
  separately. The exporter combines American Indian or Alaska Native and
  Native Hawaiian or Other Pacific Islander entries into Other before
  counting demographics. Missing and recorded unknown values remain
  separate. Discharge outcomes through day 28 split acute-care transfers
  from other live discharges and show patients with no recorded exit or
  incomplete follow-up. Exposure summaries use first-ICU hospital-county
  Tmax and maximum relative humidity on both the day of hospital admission
  and the preceding day, plus daily LGHAP PM₂.₅ on the admission date.
  Site medians and quartiles use recorded values. The frequency export
  uses completed years for age, exact Charlson scores, and exposure values
  rounded to one decimal place for pooled quantiles. Both continuous exports
  record missing values for their respective denominators.
- **Exposure and adjustment.** Use preceding-day first-ICU hospital-county
  maximum temperature and relative humidity with the same crosswalk as Aim 1. Compare 30°C with 20°C using a common
  natural temperature spline, with additional 31–35°C contrasts from the same
  fit. Pool only sites with at least 10 model observations within 1°C of each
  contrast temperature and both temperatures in the observed range.
  Adjust for age, sex, race, ethnicity, Charlson,
  calendar year and a seasonal sine/cosine pair, plus a humidity spline.
  The age-free Charlson combines codes from completed hospitalizations in
  the preceding 365 days with index present-on-admission codes. Index codes
  for myocardial infarction, cerebrovascular disease, and hemiplegia are
  excluded from the score because they can reflect the acute event.
- **Cause-specific Cox.** Fit hospital death, hospice, home discharge, and other
  live discharge separately with patient-clustered uncertainty. Death or hospice
  is a composite sensitivity. If a sparse demographic category causes
  separation, refit all exits at that site with a ridge penalty on the
  demographic indicator coefficients and record both fit statuses.
  Report proportional hazards diagnostics,
  unadjusted Aalen–Johansen estimates, and exploratory adjusted day-28
  probabilities combining the four exit hazards where all are estimable.
  `standardized_cif.csv` gives the adjusted probabilities on days 0–28
  at 20°C and 30–35°C. The site also exports the three common temperature
  coefficients and their cluster-robust covariance matrix for each primary
  endpoint. The coordinator reports a multivariate common-effect Wald test
  alongside the random-effects contrast summaries. Each curve uses all patients
  from the sites supporting that temperature, with site cohort-size weights.
  The figure displays hospital death, hospice, and discharge home. The
  site-contribution CSV lists the contributing sites by temperature.
- **Unadjusted Aalen–Johansen curves.** The site exports daily estimates
  and observed numbers at risk for the whole analysis cohort and for
  admissions at or above each observed preceding-day maximum temperature
  threshold of 20°C and 30–35°C. These cohorts are nested within each site.
  The coordinator averages site curves using the number of hospitalizations
  meeting each threshold as weights. A site contributes to a threshold
  with at least 10 qualifying hospitalizations. The figure shows a risk
  table by threshold. `--aim2-aj-export` runs just these two site exports
  when the Cox and VFD outputs already exist.
- **Day-28 risk differences and observed risk counts.** The site bootstraps
  patients as clusters with 300 refits by default. Each replicate gives
  probabilities at both temperatures for a paired risk difference. The site
  exports standard errors for the curves and risk differences, and records
  refit status in `cif_bootstrap_status.csv` and `cif_bootstrap_failures.csv`.
  Standard errors require at least 80% successful refits. The coordinator
  combines standard errors assuming independence across sites and uses the
  same cohort-size weights as for the estimates. The CSVs include pointwise
  95% intervals for all supported curves and day-28 risk differences. The
  figure shades the 20°C and 30°C curves and shows one observed risk table
  for the full cohort. For each numerical risk difference, use the same sites
  and weights at the hot temperature and its 20°C reference.
- **Ventilator-free days.** The REFER-style index-stay measure is zero for
  hospital death by day 28, and otherwise 28 minus cumulative documented
  invasive ventilation days. Carry invasive support forward up to six hours,
  stopping at the next respiratory record, end of follow-up, or day 28.
  The fit excludes early acute-transfer and LTACH exits, early hospice, early
  discharge with last support still on IMV, incomplete follow-up, and missing
  respiratory records in patients without an observed hospital death by day 28.
  Eligible live discharges are assumed alive and off IMV through day 28.
  Quasi-Poisson estimates include a ratio and standardized difference in
  mean days, with patient-clustered uncertainty.
- **COVID-era exclusion sensitivity.** Exclude all index hospital admissions
  from March 1, 2020 through December 31, 2021, inclusive, using the REFER
  study definition.
  Refit the ICU-entry Cox and 28-day VFD models with the same covariates and
  temperature contrasts. Inclusion is based on hospital admission date and
  follow-up for retained admissions runs under the usual day-28 rules.
  Return the three aggregate `covid_era_*.csv` files with the primary exports.
  These report cohort counts, model status, and estimates. The pooled
  comparison uses identical supported sites for each full-period and
  COVID-era exclusion contrast. Prehospital prognostic data were
  unavailable for adjustment.
- **Stricter OHCA phenotype sensitivity.** Refit the ICU-entry Cox and VFD
  models among patients with an ED-to-ICU or ED-to-procedural-to-ICU pathway
  under the same present-on-admission and ICU eligibility rules as the main
  cohort. Return the three `ed_pathway_*.csv` files. The pooled comparison
  uses the same supported sites for each main and restricted contrast.
- **24-hour SOFA landmark sensitivity.** Include patients with observed
  index-stay follow-up beyond hour 24. Follow-up starts at hour 24 and ends
  at the first hospital exit, censoring, or ICU day 28. For VFD, count up to
  27 free days in that window using the same death and discharge rules. Clip
  ventilation intervals to the landmark while allowing the usual six-hour
  carry-forward. Compare the standard adjustment in the full landmark risk
  set, the same model restricted to records with six observed SOFA domains,
  and the restricted model with linear SOFA added. The models use the same
  temperature contrasts as the primary analysis.
- **SOFA measurement and exports.** Use the highest organ scores recorded from
  ICU entry up to hour 24. The proxy uses arterial PaO₂ paired with documented
  FiO₂ within an hour, MAP and recorded vasoactive doses, platelets, total
  bilirubin, creatinine without urine output, and GCS without sedation
  correction. It can sum the three GCS components charted together. A missing
  organ domain leaves the total missing. The sensitivity is conditional on
  survival in the index hospital, and first-day severity can be downstream of
  temperature. Return the five aggregate `sofa_landmark_*.csv` files with
  the primary exports. They give model estimates, fit status, landmark
  coverage, coverage by domain, and counts by number of observed domains.
  The pooling script compares the two complete-SOFA models using the same
  supported sites for each endpoint and contrast.

```bash
Rscript code/post_processing/plot_aim2_cif.R output/final/aim2/adjusted_cif output/final/aim2/SITE1 output/final/aim2/SITE2
Rscript code/post_processing/plot_aim2_aj.R output/final/aim2/unadjusted_aj output/final/aim2/SITE1 output/final/aim2/SITE2
Rscript code/post_processing/reconcile_aim_cohorts.R output/final/aim1 output/final/aim2/pooled output/final/aim2/reconciled_cohorts.csv
```

## Site Scripts

### Hospital ID preflight for both aims

Run this check against each site's local hospitalization and ADT tables before
exporting either aim. It checks the first ICU hospital ID for every adult ICU
admission in the study window against `reference/clif_hospital_geography.csv`.

```bash
Rscript code/01_build_ohca_cohort.R --hospital-id-preflight output/final/hospital_preflight/SITE.csv
```

Review rows marked `requires_site_confirmation` against the site's facility
roster and verify their county FIPS. For Rush (`RUMC`), specifically confirm
which facility the observed de-identified first ICU hospital ID represents and
whether its county is Cook County, Illinois (FIPS `17031`). Rows marked
`configured_not_seen` list crosswalk hospitals without a matched first ICU
admission in the extract.

Aim 1, Aim 2, and the standalone Aalen–Johansen export run the same preflight
automatically. Their reports include OHCA counts after cohort construction.
Aim 1 writes the `.hospital_linkage.csv` sidecar listed below. Aim 2 and the
Aalen–Johansen export write `hospital_linkage.csv` inside their output
directories. Return the linkage report with the site exports. The standalone
report records OHCA counts as `NA`.

### Aim 1 hospital-county pilot

Run the cohort exporter at each site using its CLIF tables and local configuration.
The optional `CLIF_SITE_NAME` and `CLIF_TABLES_PATH` environment variables allow
an explicit site and tables path for the export. Return the seven aggregate CSVs
together. Keep the generated file names so the model runner can find the
coverage calendar next to the county-day file.

```bash
Rscript code/01_build_ohca_cohort.R --aim1-export output/final/aim1/SITE_county_day.csv
Rscript code/run_aim1.R output/final/aim1/models output/final/aim1/*_county_day.csv
Rscript code/post_processing/plot_aim1_figure1.R output/final/aim1/models output/final/aim1/figure2_ohca_dlnm
Rscript code/post_processing/plot_aim1_comparison.R output/final/aim1/models output/final/aim1/figure_s_icu supplement
```

The coordinator can audit the bundled weather and PM₂.₅ calendars and combine
site linkage returns with the configured hospital list.

```bash
Rscript code/post_processing/audit_hospital_exposures.R output/final/hospital_linkage_audit output/final/aim1/*_county_day.csv.hospital_linkage.csv
```

Figure 2 shows the primary OHCA count DLNM and two temperature densities.
The model-day density uses each fitted site-county-day once. The case
density weights the hospital-county admission-day maximum by the number
of OHCA admissions on that day, including admissions with observed
temperature whose days lack a complete modeling lag history. The figure
uses the `temperature_distributions.csv` model output. The supplementary
figure shows the all-ICU count and OHCA with the all-ICU offset.

| Site return | Contents |
|---|---|
| `SITE_county_day.csv` | Total adult ICU, probable OHCA and ED-pathway OHCA counts by hospital county and hospital admission date. |
| `SITE_county_day.csv.audit.csv` | Cohort totals and counts of unresolved or ambiguous county assignments and single-county fallbacks. |
| `SITE_county_day.csv.flow.csv` | Hospitalization and patient counts from the source extract through the study window, adult ICU cohort, cardiac-arrest screen, pathway and timing rules, and county assignment. Includes repeat hospitalizations among known patient IDs, missing patient IDs, ADT ICU segment counts, and the diagnostic table used. Timing anomalies are listed separately. |
| `SITE_county_day.csv.coverage.csv` | A complete study calendar for each county in the crosswalk, with observed ICU counts and a `site_status` column for sites to complete from reporting records. |
| `SITE_county_day.csv.transfers.csv` | Counts by county-day and admission source (`outside_hospital` for CLIF `osh`, `other_known`, or `unknown`). Includes acute-care transfer out, missing discharge information, and multiple or missing hospital IDs in ADT. Multiple ADT hospital IDs are a proxy for a within-system move. |
| `SITE_county_day.csv.subgroups.csv` | Total adult ICU, probable OHCA and ED-pathway OHCA counts by county-day for each age, sex, race and ethnicity variable. Each variable partitions the cohort separately. Unknown categories are retained. |
| `SITE_county_day.csv.hospital_linkage.csv` | First-ICU hospital IDs seen in ADT, matched crosswalk IDs and counties, and aggregate ICU/OHCA counts. Flags missing, ambiguous and unmatched IDs, single-county fallback, and configured hospitals with no first-ICU encounters. |

The export assigns the county of the first ICU hospital using `adt.hospital_id`
and groups admissions by local source hospital admission date. Hospitals in
the same county contribute to one county-day within each system. The transfer
and subgroup files also retain unresolved counties as missing FIPS values so
their site totals can be reconciled against the assignment audit.

For the coverage calendar, enter `reporting` for a confirmed complete day,
`incomplete` for a partial feed, `not_reporting` for an interruption, or
`inactive` if the hospital county was outside its operating or study coverage.
Use a blank or `unknown` when coverage cannot be established. With a calendar,
an empty county-day becomes zero only if explicitly marked `reporting`.
Observed days marked incomplete, not reporting, or inactive are excluded from
model fitting. Older count files without a calendar use the original pilot
rule for inferred zeros. Missing weather can interrupt a lag history.
The count model on positive-ICU days uses the same denominator eligibility as
the offset model. Set `AIM1_HOT_C` to evaluate a different hot temperature
against the 20°C reference. Use a distinct output directory for each contrast.
The support flag requires both temperatures within the fitted exposure range
and at least ten model observations within 1°C of each temperature.
The primary contrast is 30°C versus 20°C over lag days 0–5. Additional fixed
contrasts at 31–35°C use the same 20°C reference. The local-percentile model
uses each site's 95th percentile and median instead. Check the contributing
sites for each pooled result, particularly near the upper temperature tail.
`site_reference_sensitivity.csv` and `pooled_reference_sensitivity.csv`
compare fixed hot temperatures with every whole degree from 15°C through 25°C using the same fitted
models and county-days. The support rule is applied to each contrast before
pooling, with the two PM2.5 models pooled over the same sites at each reference.

`site_partial_lags.csv` and `pooled_partial_lags.csv` report cumulative
associations through each lag day from the full lag 0–5 fits. The separate
`lag_0_1` and `lag_0_2` models refit the OHCA count model using two and three lag
days, respectively, with a separate coefficient for each lag. Their shorter
history requirement can change the set of eligible model days.

The standard Aim 1 runner includes the daily PM2.5 sensitivity using the
2018–2024 LGHAP county-day Parquet files bundled in `exposome/lghap_pm25_county/`.
It reads the years used by the study and joins PM2.5 by county and date.
`AIM1_LGHAP_DIR` can override the bundled directory. Alternatively, set
`AIM1_PM25_CSV` to a CSV with `county_fips` (five digits), `date` (YYYY-MM-DD),
and `pm25_ug_m3`.

`pm25_sensitivity.csv` reports the OHCA count model with a three-degree-of-freedom
natural spline for same-day PM2.5 alongside its baseline fit on the same complete county-days.
The pooled comparison uses the same sites in both models. Coverage and input
checksums are recorded in `coverage.csv` and `input_manifest.csv`.
Set `AIM1_HISTORICAL_DIR` to the directory with
previous admission-rate exports to run the historical weather comparison.
`fixest` enables the optional time-stratified conditional Poisson sensitivity.
The runner writes site estimates, pooling and shared-date sensitivity results,
coverage, reduced coefficients and covariance matrices, model status, and
input checksums.

When a `SITE_county_day.csv.subgroups.csv` sidecar is available, the runner
checks that the subgroup counts reconcile to the county-day export and fits
temperature interactions for age (65+ versus 18–64), sex (female versus male),
and race (Black versus recorded non-Black). Black versus White is a race
sensitivity. Unknown values are excluded from the corresponding contrast.
Both groups share the lag 0–5 basis and temperature contrast and can have
different humidity and calendar associations and county intercepts. The
offset fit uses the log of each group's ICU admissions and requires a positive
denominator in that group. The count fit includes eligible days with zero
subgroup admissions.

`subgroup_site_estimates.csv` and `subgroup_pooled_estimates.csv` give each
within-group ratio and the direct interaction (target group's temperature
ratio divided by the reference group's). Site intervals account for same-day
dependence between groups and counties and serial dependence over 14 days.
The pooled intervals use REML with modified Hartung–Knapp. The estimates are
exploratory and intervals are nominal. Fit errors and missing inputs appear
in `subgroup_model_status.csv`.

1. `00_install_or_restore_packages.R`: installs missing required R packages into the project-local library.
2. `01_build_ohca_cohort.R`: builds adult ICU OHCA hospitalizations using present-on-admission cardiac arrest diagnosis codes and applies hospital-aware county assignment.
3. `01b_ohca_ed_death_never_icu.R`: counts OHCA-diagnosis patients who arrived to the ED, stayed only in ED locations, died there, and never reached ICU.
4. `02_build_icu_exposure_series.R`: builds the all-ICU daily patient-address exposure series used as the comparison denominator for daily OHCA models.
5. `04_dlnm_primary_and_sensitivity.R`: fits primary, pollution-adjusted, MRT-reference, time-adjustment sensitivity, and stratified DLNM models, including cumulative lag-window and day-specific hot-temperature contrasts from lag 0 through lag 5.
6. `04c_lag30_diagnostic_plots.R`: creates count-model lag-30 diagnostic summaries and figures for lag-window justification.
7. `04d_ohca_icu_admission_rate_dlnm.R`: fits OHCA-per-ICU-admission-rate DLNMs with the same count-model denominator across strata.
8. `04e_rate_lag30_diagnostic_plots.R`: creates OHCA-per-ICU-admission-rate lag-30 diagnostic summaries and figures using the total ICU admissions denominator.
9. `04b_case_crossover_dlnm.R`: fits time-stratified case-crossover DLNMs.
10. `04f_case_crossover_lag30_diagnostic_plots.R`: creates time-stratified case-crossover lag-30 diagnostic summaries for lag-specific and cumulative lag-window manuscript figures.
11. `10_ohca_icu_72h_phenotypes.R`: creates structured 72-hour ICU OHCA phenotypes using awake/neuro evidence beginning at ICU hour 12, descriptive tables, admission-temperature density exports, and multinomial phenotype-assignment models using admission-day temperature and humidity plus 0-1, 0-3, and 0-5 day exposure-window sensitivities.
12. `11_ohca_icu_competing_risks.R`: fits 72-hour Fine-Gray competing-risk models for time to awake-and-extubated recovery versus death before awake/extubated, with awake/neuro evidence beginning at ICU hour 12, using admission-day temperature and humidity plus 0-1, 0-3, and 0-5 day exposure-window sensitivities.
13. `12_ohca_icu_imv24_time_to_event.R`: fits an IMV-24 landmark competing-risk analysis for successful extubation, death/hospice discharge, and tracheostomy after 24 hours of IMV, with admission temperature adjusted for age, sex, and race.
14. `13_ohca_icu_imv12_discharge_multinomial.R`: fits an IMV-duration >=12-hour multinomial model for final discharge outcome: death/hospice, LTACH with tracheostomy, alive discharge home, or alive discharge SNF.
15. `07_export_federated_results.R`: writes DLNM, ED-only death, and 72-hour phenotype aggregate site files plus selected site-level figure PNGs for federated pooling and visual QC.

## Optional Tables

The workflow can run with the required cohort/modeling tables only, but the 72-hour phenotype models are strongest when these optional CLIF tables are available:

- `clif_respiratory_support`: IMV trajectories, duration, 72-hour extubation evidence, and competing-risk awake/extubated timing.
- `clif_patient_assessments`: GCS, RASS, AVPU, SAT, and SBT evidence.
- `clif_medication_admin_continuous`: vasopressor prevalence and cardiovascular SOFA support.
- `clif_labs`: laboratory components of SOFA at 24, 48, and 72 hours.
- `clif_vitals`: last-vital fallback for death timing in the competing-risk model plus MAP, SpO2, and weight inputs for SOFA.

## Privacy Boundary

Only `output/final/federated_exports/` should be shared. This folder contains aggregate DLNM, ED-only death, and 72-hour phenotype CSVs plus selected site-level PNG figures. The scripts intentionally keep row-level CLIF-derived working files under `output/intermediate/`, which is git-ignored and should remain local.

## Post-Processing

After aggregate site exports are available, pooled analyses and manuscript figures can be run from `code/post_processing/`. For example:

```bash
Rscript code/post_processing/90_pool_federated_results.R
```
