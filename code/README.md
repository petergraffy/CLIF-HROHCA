# CLIF-HROHCA site rerun

## 1. Set up

Clone the repository and use the study revision supplied by the coordinating
center.

```sh
git clone https://github.com/petergraffy/CLIF-HROHCA.git
cd CLIF-HROHCA
```

From the repository root, copy `config/config_template.json` to
`config/config.json` and edit these fields.

```json
{
  "site_name": "UCMC",
  "tables_path": "/path/to/CLIF/2.1/tables",
  "file_type": "parquet"
}
```

Use your exact label from `reference/clif_hospital_geography.csv` and set
`file_type` to `parquet` or `csv`. Use forward slashes in Windows paths.
Both aims use the same local CLIF 2.1 extract. Keep available diagnosis
history before 2018 and follow-up records after 2024. Weather and PM₂.₅
are bundled.

Include patient, hospitalization, ADT, and hospital or admission diagnosis
tables. Aim 2 also uses respiratory support for ventilator-free days and
labs, vitals, continuous medications, and patient assessments for SOFA.

## 2. Run both aims

```sh
Rscript code/run_site_analysis.R
```

The runner installs missing R packages, checks hospital linkage, exports Aim 1
counts and all six local model results (30–35°C), and runs the full Aim 2
export. It reads only the CLIF columns needed by the analyses. The completed
run is in `output/final/site_rerun/<SITE>/`. The folder to review for
upload is `output/final/site_rerun/<SITE>/box_return/<SITE>/`.

If the run stops at hospital linkage, follow the
[hospital ID troubleshooting steps](../config/README.md#resolve-hospital-ids).

## 3. Review and upload to Box

1. Review the Aim 1 hospital linkage CSV against your facility roster. Record
   unresolved IDs or counties in `<SITE>_rerun_notes.txt`. Rush should
   confirm its flagged de-identified ID and Cook County (FIPS `17031`).
2. Check `<SITE>_county_day.csv.coverage.csv`. Blank `site_status` values
   mean unknown, so days without observed admissions stay unclassified.
   If your reporting records establish coverage, edit only `site_status`
   and rerun the same command to apply the edits to the local models.
   Use `reporting`, `incomplete`, `not_reporting`, `inactive`, or `unknown`.
   Use `reporting` only when all in-scope facilities reported completely.
   Preserve the other columns and leading zeros in county FIPS.
3. In `box_return/<SITE>/`, check for six Aim 1 model files, three Aim 1 audit
   CSVs, and 32 Aim 2 files. Complete the notes file in that folder
   with the CLIF extract details, reporting or linkage issues, and missing
   results. Review the remaining aggregate outputs under your site's
   sharing policy. The Aim 1 RDS files in `box_return/` omit the county
   coverage summary. The four daily files below are available locally.

| Daily-count CSV | Contents |
|---|---|
| `<SITE>_county_day.csv` | ICU and OHCA admissions by county-day |
| `<SITE>_county_day.csv.coverage.csv` | Daily reporting calendar and observed ICU counts |
| `<SITE>_county_day.csv.transfers.csv` | Admission-source and transfer counts by county-day |
| `<SITE>_county_day.csv.subgroups.csv` | OHCA and ICU counts by county-day and subgroup |

Zip the reviewed `box_return/<SITE>/` folder as `<SITE>_CLIF_HROHCA_rerun.zip`.
Upload the ZIP to the study's shared Box folder using the coordinating
center's invitation and confirm it appears there. Keep source CLIF files,
local configuration, and run logs at your site.

If you already ran both aims, prepare the same upload folder from the
existing run without fitting the models again:

```sh
Rscript code/prepare_site_return.R YOUR_SITE /path/to/site_run /path/to/new_box_return
```
