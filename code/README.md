# Site workflow

Run the commands from the repository root. Replace `SITE` with the exact
label from `reference/clif_hospital_geography.csv`.

1. **Set up the run.** Use the analysis revision, local CLIF extract, and R
   package setup in the [site rerun guide](../docs/site_rerun_instructions.md#1-set-up-the-rerun).
   Use the same CLIF 2.1 extract for both aims.
2. **Verify hospital IDs and counties.** Run the preflight and review its CSV
   against your facility roster. Resolve or report flagged IDs and counties.
   Rush should confirm its de-identified ID and Cook County assignment.

   ```sh
   Rscript code/01_build_ohca_cohort.R --hospital-id-preflight output/final/site_preflight/SITE.csv
   ```

3. **Run both exports.** The commands below use the county-day option for
   Aim 1. If daily counts must stay local, follow the [model-results-only
   instructions](../docs/site_rerun_instructions.md#3-run-both-exports).

   ```sh
   Rscript code/01_build_ohca_cohort.R --aim1-export output/final/site_rerun/SITE/aim1/SITE_county_day.csv
   Rscript code/01_build_ohca_cohort.R --aim2-export output/final/site_rerun/SITE/aim2
   ```

4. **Complete the Aim 1 coverage calendar.** Fill only the `site_status`
   column in `SITE_county_day.csv.coverage.csv` using your reporting records.
   Complete it before fitting Aim 1 locally.
   [Coverage definitions](../docs/site_rerun_instructions.md#complete-the-aim-1-coverage-calendar)
5. **Return one ZIP.** Include both aim folders and `SITE_rerun_notes.txt`.
   Use the [exact return checklist](../docs/site_rerun_instructions.md#4-return-one-bundle).
