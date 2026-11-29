# CLIF-HROHCA site rerun

Run both aims locally against the **same CLIF 2.1 extract**. Aim 1 exports
daily adult ICU and OHCA counts for the coordinating center to model. Aim 2
fits the 28-day hospital outcomes and ventilator-free-days models at your
site and exports aggregate results. Return one bundle containing **39
generated files and one site notes file**.

## 1. Set up the rerun

1. From the repository root, use the analysis revision below and record the
   result of `git rev-parse HEAD` in your site notes. Use a fresh checkout or
   fetch the revision if it is missing locally.

   ```sh
   git switch --detach c021a3fb644de2b0f69a4a5b81ac98632249c22d
   git rev-parse HEAD
   ```

2. Copy `config/config_template.json` to `config/config.json`. Set
   `site_name` to the exact label in `reference/clif_hospital_geography.csv`,
   `tables_path` to your local CLIF directory, and `file_type` to `parquet`
   or `csv`. Use forward slashes in the path on Windows. If you ran the pilot
   with environment overrides, check that `CLIF_SITE_NAME`,
   `CLIF_TABLES_PATH`, and `CLIF_FILE_TYPE` agree with this run. Daymet
   weather and daily LGHAP PM₂.₅ are bundled in the checkout.
3. Use the available source extract for hospital admissions from January 1,
   2018 through December 31, 2024. Retain available earlier hospitalization
   and diagnosis history for the Charlson lookback and later records needed
   for 28-day follow-up.

   - **Both aims:** `clif_patient`, `clif_hospitalization`, `clif_adt`, and
     `clif_hospital_diagnosis` (with present-on-admission coding) or
     `clif_admission_diagnosis`. The script uses hospital diagnosis when
     both are present.
   - **Aim 2 ventilator-free days and first-day SOFA:** Include
     `clif_respiratory_support`. Include `clif_labs`, `clif_vitals`,
     `clif_medication_admin_continuous`, and `clif_patient_assessments`
     for the SOFA sensitivity. Note any unavailable or partially covered
     tables in your return.

4. Install missing R packages from the repository root. Both commands use
   the repository's local R library. Run the one for your shell.

   ```sh
   Rscript -e 'source("code/00_project_functions.R"); install_missing_packages(".", c("arrow", "dplyr", "jsonlite", "lubridate", "readr", "stringr", "tidyr", "comorbidity", "survival", "sandwich"))'
   ```

   ```powershell
   'source("code/00_project_functions.R"); install_missing_packages(".", c("arrow", "dplyr", "jsonlite", "lubridate", "readr", "stringr", "tidyr", "comorbidity", "survival", "sandwich"))' | Rscript -
   ```

## 2. Verify facility-to-county linkage

Replace `SITE` in the commands with your exact crosswalk label, such as
`UCMC`. Use a fresh output folder for each rerun to keep earlier pilot
files out of the return.

```sh
Rscript code/01_build_ohca_cohort.R --hospital-id-preflight output/final/site_preflight/SITE.csv
```

Compare the first-ICU hospital IDs and county FIPS with your facility roster.
Review `requires_site_confirmation` and `configured_not_seen` rows, and check
whether any facilities in scope are missing from the crosswalk. Report any
discrepancies to the coordinating center, including the local hospital ID,
facility, correct county FIPS if known, and relevant dates. Coordinate any
crosswalk correction before using the affected export for pooling. An
unresolved ID at a single-county site can receive a provisional county.
At a multi-county site the county stays missing.

**Rush (`RUMC`)** should confirm which facility the flagged de-identified
first-ICU ID represents and whether Cook County, Illinois (FIPS `17031`),
is correct. Record the confirmation or outstanding question in the site
notes. Keep the standalone preflight CSV locally. Both exports repeat the
check and generate return copies with OHCA counts.

## 3. Run both exports

Run these two commands from the repository root. Check that each command
finishes successfully and that its files match the checklist below. The
full Aim 2 run includes the Aalen–Johansen outputs and uses 300 patient-level
bootstrap refits by default. Clear any `CLIF_AIM2_BOOTSTRAP_REPS` override
used for pilot testing. The coordinating center will fit Aim 1 models and
produce the pooled results and figures.

```sh
Rscript code/01_build_ohca_cohort.R --aim1-export output/final/site_rerun/SITE/aim1/SITE_county_day.csv
Rscript code/01_build_ohca_cohort.R --aim2-export output/final/site_rerun/SITE/aim2
```

### Complete the Aim 1 coverage calendar

Edit only the `site_status` column in `SITE_county_day.csv.coverage.csv`,
using extract or reporting records for each county-day. Preserve every row
and keep county FIPS as five-character text, including leading zeros.

| `site_status` | When to use it |
|---|---|
| `reporting` | Complete reporting from all in-scope facilities for that county-day. A day with no observed ICU admissions becomes a zero only with this status. |
| `incomplete` | Partial reporting, for example one in-scope hospital's feed was missing. |
| `not_reporting` | A known reporting interruption for the county-day. |
| `inactive` | The county was outside the site's operating or study coverage. |
| `unknown` or blank | Reporting completeness could not be established. |

Use reporting records to establish completeness even when the file shows
admissions. Explain any gaps or changes in facility coverage in the site notes.

## 4. Return one bundle

Zip the `output/final/site_rerun/SITE/` folder as
`SITE_CLIF_HROHCA_rerun.zip` and send it through the coordinating center's
approved study transfer channel. Keep the `aim1/` and `aim2/` folders and
generated filenames. Include status and coverage files even when an endpoint
or sensitivity cannot be estimated. A header-only results file can be
expected when its associated status file documents the reason. Keep local
CLIF tables, configuration, row-level outputs, and run logs at your site.

### Aim 1 — seven CSVs in `aim1/`

| Filename | Contents |
|---|---|
| `SITE_county_day.csv` | Adult ICU, probable OHCA, and stricter ED-pathway OHCA counts by county-day. |
| `SITE_county_day.csv.audit.csv` | Cohort totals, unresolved assignments, ambiguous IDs, and county fallback counts. |
| `SITE_county_day.csv.flow.csv` | Cohort flow, unique patients, repeat hospitalizations, diagnosis source, and timing exclusions. |
| `SITE_county_day.csv.coverage.csv` | County-day reporting calendar with site-reviewed `site_status`. |
| `SITE_county_day.csv.transfers.csv` | Counts by admission source, acute-care transfers out, and ADT hospital ID coverage. |
| `SITE_county_day.csv.subgroups.csv` | Age, sex, race, and ethnicity counts with subgroup-specific ICU denominators. |
| `SITE_county_day.csv.hospital_linkage.csv` | Facility linkage, county assignments, confirmation flags, and ICU/OHCA counts. |

### Aim 2 — 31 CSVs and one TXT in `aim2/`

| Contents | Exact filenames |
|---|---|
| Linkage, cohort flow, and follow-up | `hospital_linkage.csv`, `cohort_flow.csv`, `coverage.csv`, `vfd_status.csv` |
| Primary Cox and VFD results and diagnostics | `estimates.csv`, `model_status.csv`, `proportional_hazards.csv`, `temperature_parameters.csv` |
| Unadjusted Aalen–Johansen curves and observed numbers at risk | `aalen_johansen.csv`, `aalen_johansen_temperature_threshold.csv` |
| Adjusted cumulative incidence and day-28 probabilities | `standardized_cif.csv`, `standardized_day28.csv` |
| Bootstrap uncertainty and refit status | `cif_bootstrap_se.csv`, `day28_risk_difference_se.csv`, `cif_bootstrap_status.csv`, `cif_bootstrap_failures.csv` |
| COVID-era exclusion sensitivity | `covid_era_coverage.csv`, `covid_era_estimates.csv`, `covid_era_model_status.csv` |
| Stricter ED-pathway OHCA sensitivity | `ed_pathway_coverage.csv`, `ed_pathway_estimates.csv`, `ed_pathway_model_status.csv` |
| 24-hour SOFA landmark sensitivity | `sofa_landmark_coverage.csv`, `sofa_landmark_domain_counts.csv`, `sofa_landmark_domains.csv`, `sofa_landmark_estimates.csv`, `sofa_landmark_status.csv` |
| Manuscript Table 1 characteristics, discharge outcomes, and exposure summaries | `table1_continuous_summary.csv`, `table1_demographics.csv`, `table1_discharge_outcomes.csv`, `table1_distributions.csv` |
| Analysis specification and R session information | `specification.txt` |

### Site notes — one TXT beside the two folders

Create `SITE_rerun_notes.txt` with the site label, Git commit SHA, CLIF
version, extract date or internal version, and run date. Record facility and
county confirmations or unresolved flags, known reporting gaps and which
periods you could verify, and any missing inputs, deviations, or failed
exports. If a file could not be generated, name it and give the reason.
