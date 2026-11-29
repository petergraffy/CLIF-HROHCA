# CLIF-HROHCA site rerun

Run both aims on the same local CLIF 2.1 extract. For **Aim 1**, choose one
return option. Send county-day counts if your site can share them, or keep
daily counts local and send fitted model results. **Every site sends the
Aim 2 export.**

## 1. Clone the repository and set the revision

Make sure you have repository access, Git, and R with `Rscript` on your path.
Keep this page open while you check out the validated analysis revision.
Stay at the repository root for the rest of the workflow.

```sh
git clone https://github.com/petergraffy/CLIF-HROHCA.git
cd CLIF-HROHCA
git switch --detach df231039d7a7aaff217eaabb6713f4ac4ae0bb42
git rev-parse HEAD
```

If you already cloned the repository, run `git fetch origin` from its root
before checking out the revision. Use a clean checkout and a fresh output
folder. Record the SHA printed by `git rev-parse HEAD` in your site notes.

## 2. Configure the site and install R packages

Use the exact site label from `reference/clif_hospital_geography.csv`.
The examples use `UCMC`. Set `site` once in the same terminal you use
for the rest of the instructions.

**macOS/Linux**

```sh
site="UCMC"
return_dir="output/final/site_rerun/${site}"
local_aim1="output/final/site_local/${site}"
if [ ! -f config/config.json ]; then
  cp config/config_template.json config/config.json
fi
```

**Windows PowerShell**

```powershell
$site = "UCMC"
$return_dir = "output/final/site_rerun/${site}"
$local_aim1 = "output/final/site_local/${site}"
if (-not (Test-Path "config/config.json")) {
  Copy-Item config/config_template.json config/config.json
}
```

Edit `config/config.json` to match your site and local CLIF table directory.
Use `parquet` or `csv` for `file_type`. Use forward slashes in Windows
paths. The `CLIF_SITE_NAME`, `CLIF_TABLES_PATH`, and `CLIF_FILE_TYPE`
environment variables override the config if set.

```json
{
  "site_name": "UCMC",
  "tables_path": "/path/to/CLIF/2.1/tables",
  "file_type": "parquet"
}
```

Use the available extract for hospital admissions from January 1, 2018
through December 31, 2024. Retain available earlier hospitalization and
diagnosis history for the Charlson lookback and later records for 28-day
follow-up.

- **Both aims** use `clif_patient`, `clif_hospitalization`, `clif_adt`, and
  either `clif_hospital_diagnosis` with present-on-admission coding or
  `clif_admission_diagnosis`. When both exist, the script uses hospital
  diagnoses.
- **Aim 2** uses `clif_respiratory_support` for ventilator-free days and
  first-day SOFA. Provide `clif_labs`, `clif_vitals`,
  `clif_medication_admin_continuous`, and `clif_patient_assessments`
  for the SOFA sensitivity. Record missing inputs in your site notes.

Choose one package setup command. Both use the repository's local R library.
Daymet weather and daily LGHAP PM₂.₅ are bundled.

| Aim 1 return option | Command |
|---|---|
| County-day counts | `Rscript code/00_install_or_restore_packages.R` |
| Model results only | `Rscript code/00_install_or_restore_packages.R --aim1-models` |

## 3. Verify hospital IDs and counties

```sh
Rscript code/01_build_ohca_cohort.R --hospital-id-preflight "output/final/site_preflight/${site}.csv"
```

Compare first-ICU hospital IDs and county FIPS with your facility roster.
Review rows marked `requires_site_confirmation` or `configured_not_seen`
and look for in-scope facilities missing from the crosswalk. Report any
discrepancies to the coordinating center with the facility, local ID,
county FIPS if known, and applicable dates. Coordinate any corrections
before submitting the affected exports. **Rush (`RUMC`)** should confirm
the flagged de-identified ID and whether its county is Cook County,
Illinois (FIPS `17031`). Keep the standalone preflight CSV locally and
summarize the review in your site notes.

## 4. Prepare one Aim 1 return

### Option A. County-day counts

```sh
Rscript code/01_build_ohca_cohort.R --aim1-export "${return_dir}/aim1/${site}_county_day.csv"
```

Complete the coverage calendar below. Return the seven generated CSVs in
`aim1/`. The coordinating center fits the models.

```text
SITE_county_day.csv
SITE_county_day.csv.audit.csv
SITE_county_day.csv.flow.csv
SITE_county_day.csv.coverage.csv
SITE_county_day.csv.transfers.csv
SITE_county_day.csv.subgroups.csv
SITE_county_day.csv.hospital_linkage.csv
```

### Option B. Model results only

```sh
Rscript code/01_build_ohca_cohort.R --aim1-export "${local_aim1}/${site}_county_day.csv"
```

Complete the coverage calendar below **before fitting the models locally**.
Keep the county-day inputs in `site_local/`. Then use the commands under
[Fit Aim 1 locally](#fit-aim-1-locally-option-b-only).

### Complete the coverage calendar for either option

Edit only `site_status` in `SITE_county_day.csv.coverage.csv`. Confirm
coverage from extract or reporting records, even on days with admissions.
Preserve every row and keep county FIPS as five-character text, including
leading zeros.

| `site_status` | Use when |
|---|---|
| `reporting` | All in-scope facilities reported completely that day. An empty day is treated as zero only with this status. |
| `incomplete` | Reporting was partial, such as when one facility's feed was missing. |
| `not_reporting` | A known interruption prevented reporting that day. |
| `inactive` | The county was outside the site's operating or study coverage. |
| `unknown` or blank | Reporting completeness could not be established. |

### Fit Aim 1 locally (Option B only)

Use the bundled exposure files. Leave `AIM1_PM25_CSV`, `AIM1_LGHAP_DIR`,
and `AIM1_HISTORICAL_DIR` unset. Run the commands for your shell to fit
30–35°C contrasts and copy the three aggregate audit files.

**macOS/Linux**

```sh
for hot in 30 31 32 33 34 35; do
  AIM1_HOT_C="$hot" Rscript code/run_aim1.R --site-results \
    "${return_dir}/aim1/${site}_aim1_${hot}c.rds" \
    "${local_aim1}/${site}_county_day.csv" || break
done
for suffix in audit flow hospital_linkage; do
  cp "${local_aim1}/${site}_county_day.csv.${suffix}.csv" "${return_dir}/aim1/"
done
```

**Windows PowerShell**

```powershell
foreach ($hot in 30..35) {
  $env:AIM1_HOT_C = "$hot"
  Rscript code/run_aim1.R --site-results "${return_dir}/aim1/${site}_aim1_${hot}c.rds" "${local_aim1}/${site}_county_day.csv"
  if ($LASTEXITCODE -ne 0) { break }
}
Remove-Item Env:AIM1_HOT_C -ErrorAction SilentlyContinue
foreach ($suffix in "audit", "flow", "hospital_linkage") {
  Copy-Item "${local_aim1}/${site}_county_day.csv.${suffix}.csv" "${return_dir}/aim1/"
}
```

Verify that `aim1/` contains exactly these nine files. Daily counts,
the daily coverage calendar, and daily transfer and subgroup CSVs stay local.

```text
SITE_aim1_30c.rds
SITE_aim1_31c.rds
SITE_aim1_32c.rds
SITE_aim1_33c.rds
SITE_aim1_34c.rds
SITE_aim1_35c.rds
SITE_county_day.csv.audit.csv
SITE_county_day.csv.flow.csv
SITE_county_day.csv.hospital_linkage.csv
```

## 5. Run Aim 2

Use the same command for either Aim 1 option. The full export includes
Aalen–Johansen estimates and 300 patient-cluster bootstrap refits by
default. Leave `CLIF_AIM2_BOOTSTRAP_REPS` unset.

```sh
Rscript code/01_build_ohca_cohort.R --aim2-export "${return_dir}/aim2"
```

Return all 31 CSVs and `specification.txt` in `aim2/`. Include fit-status
and coverage files. Some results files may contain only headers when the
corresponding model could not be estimated.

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

## 6. Package and upload to Box

Create `SITE_rerun_notes.txt` beside `aim1/` and `aim2/` in your site
return folder. Include these details.

- Site label, Aim 1 return option, Git commit SHA, CLIF version, extract
  date or version, and run date.
- Facility and county confirmations or outstanding flags, reporting gaps,
  and the periods you could verify.
- Missing inputs, deviations, or failed exports. Name any missing file and
  give the reason.

Check the two file lists before zipping the site return folder. It should
contain `aim1/`, `aim2/`, and `SITE_rerun_notes.txt`. Keep source CLIF
tables, local configuration, preflight CSVs, run logs, and any files under
`site_local/` at your site. Move any earlier ZIP aside before making the
new one.

**macOS/Linux**

```sh
(cd output/final/site_rerun && zip -r "${site}_CLIF_HROHCA_rerun.zip" "${site}" -x '*/.DS_Store')
```

**Windows PowerShell**

```powershell
Compress-Archive -Path "$return_dir" -DestinationPath "output/final/site_rerun/${site}_CLIF_HROHCA_rerun.zip"
```

Open the study's shared Box return folder using the coordinating center's
invitation. Upload `SITE_CLIF_HROHCA_rerun.zip` from
`output/final/site_rerun/` and confirm the ZIP appears in the study folder.
Contact the coordinating center if you need the invitation or upload access.
