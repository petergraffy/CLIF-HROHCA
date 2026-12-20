# Coordinating-center workflow

Collect one [return bundle](../README.md#3-review-and-upload-to-box)
per site. Review facility linkage, county-day coverage, and the site notes.

Run from the repository root with `arrow`, `dplyr`, `dlnm`, `metafor`,
`readr`, and `tidyr` available to R. Add the remaining site paths to the
first three commands.

```sh
Rscript code/post_processing/audit_hospital_exposures.R output/final/hospital_linkage_audit output/final/site_rerun/UCMC/aim1/UCMC_county_day.csv.hospital_linkage.csv output/final/site_rerun/NU/aim1/NU_county_day.csv.hospital_linkage.csv
Rscript code/run_aim1.R output/final/aim1/models output/final/site_rerun/UCMC/aim1/UCMC_county_day.csv output/final/site_rerun/NU/aim1/NU_county_day.csv
Rscript code/post_processing/pool_aim2.R output/final/aim2/pooled output/final/site_rerun/UCMC/aim2 output/final/site_rerun/NU/aim2
Rscript code/post_processing/reconcile_aim_cohorts.R output/final/site_rerun output/final/aim2/pooled output/final/aim2/reconciled_cohorts.csv
```

The Cox forest plot shows pooled temperature hazard ratios and adds adjustment covariates when available.

```sh
Rscript code/post_processing/plot_aim2_cox.R output/final/cause_specific_cox output/final/aim2/pooled
```

For an existing site return, generate the additional aggregate Cox file without rerunning Aim 1 or the other Aim 2 analyses:

```sh
Rscript code/01_build_ohca_cohort.R --aim2-cox-export output/final/aim2-cox
```

Use the same CLIF extract and linkage as the primary analysis. Review and
return `cox_covariate_estimates.csv`. Place it alongside the matching
`estimates.csv` before pooling. The figure's source CSV includes the
number of sites contributing to each contrast.

Pass one input per site to `run_aim1.R`. Use the county-day CSV when the
site returns the complete set of daily-count files. If the site withholds
daily-count files, pass its RDS for that temperature.
The primary run defaults to 30°C. For 31–35°C, set `AIM1_HOT_C` to the
temperature being pooled, pass the matching RDS inputs, and use a separate
output directory such as `models_35c`. Use the same release for local fits
and pooling. The runner checks that the analysis code, crosswalk, bundled
exposure files, and target temperature match.

Results from before the OHSU hospital ID correction remain eligible when
the site's crosswalk rows match the current reference and the rest of the
signature is compatible. Pool from a Git checkout with revision `c89eff7`
in its history so the runner can verify those rows.

If a site ran with its own crosswalk copy, set `AIM1_RETURN_CROSSWALK` to
the exact CSV used for the fit. The pooling runner checks the file's
fingerprint against the RDS and verifies that the site's hospital IDs,
numeric aliases, and counties match the shared reference. The other
signature checks still apply.

```sh
Rscript code/run_aim1.R output/final/aim1/models_30c output/final/site_rerun/UCMC/aim1/UCMC_county_day.csv output/final/site_rerun/NU/aim1/NU_aim1_30c.rds
```

`site_return_types.csv` records the input type for each site. Shared-date
uncertainty requires at least two eligible county-day sites, and the
temperature density panels use county-day sites only. With model results
alone, the figure displays the pooled and site curves.

Use the model and bootstrap status files, coverage reports, and site
contributions to review estimability before assembling the manuscript.
The [manuscript plan](../../docs/aim2_revision.md) gives the figure and
table order.

| Script | Output |
|---|---|
| `plot_study_sites_exposures.R` | Four-panel CONUS study-site and exposure map |
| `plot_clif_site_map.R` | Standalone CLIF site map |
| `plot_aim1_pooled_curve.R` | Pooled OHCA count DLNM curve with hospital county-day and OHCA admission densities when using `--full-densities` |
| `plot_aim1_figure1.R` | Supplemental site-specific OHCA DLNM curves and exposure densities |
| `plot_aim1_comparison.R` | OHCA, all-ICU, and ICU-offset curve comparison |
| `plot_aim1_exposure_response.R` | Site and pooled DLNM curves and hot-temperature support |
| `plot_aim1_lag_profiles.R` | Lag-specific and cumulative associations |
| `plot_aim1_count_forest.R` | Pooled OHCA count ratios at 30–35°C versus 20°C |
| `plot_aim1_reference_heatmap.R` | OHCA count ratios at 30–35°C across 15–25°C references |
| `plot_aim1_reference_sensitivity.R` | Reference-temperature sensitivity |
| `plot_aim2_aj.R` | Unadjusted Aalen–Johansen curves with observed numbers at risk |
| `plot_aim2_cif.R` | Adjusted cumulative incidence curves and observed numbers at risk |
| `plot_aim2_cox.R` | Pooled cause-specific Cox hazard ratios |
