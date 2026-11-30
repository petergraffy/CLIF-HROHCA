# Local site configuration

Copy `config_template.json` to `config.json`. Set `site_name` to the exact
label in `reference/clif_hospital_geography.csv`, `tables_path` to your local
CLIF 2.1 table directory, and `file_type` to `parquet` or `csv`.

```json
{
  "site_name": "YOUR_SITE_NAME",
  "tables_path": "C:/path/to/local/CLIF/2.1/tables",
  "file_type": "parquet"
}
```

The site exports use the county of the first ICU hospital. Verify the
assignment using the [linkage report produced by the site runner](../code/README.md#3-review-and-upload-to-box).

The environment variables `CLIF_SITE_NAME`, `CLIF_TABLES_PATH`, and
`CLIF_FILE_TYPE` override the corresponding config values. Git ignores
`config.json` so local paths stay local.

### Resolve hospital IDs

Run the linkage check on its own from the repository root:

```sh
Rscript code/01_build_ohca_cohort.R --hospital-id-preflight output/final/hospital_linkage_preflight.csv
```

For `unmapped_id` rows, confirm which facility each `observed_hospital_ids`
value represents. Save a local CSV with columns `observed_hospital_id` and
`hospital_id`. Use one row per local ID and use the corresponding `hospital_id`
from your site's rows in `reference/clif_hospital_geography.csv`. Add
`"hospital_id_aliases_path": "/path/to/local/hospital_aliases.csv"` to
`config/config.json`. Keep the alias CSV outside the repository and the return
folder. For `missing_id` or `ambiguous_id`, review the first ICU ADT records
with your CLIF data team. Rerun the check and verify the county assignments
before running both aims.
