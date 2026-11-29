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
assignment using the
[hospital ID preflight](../docs/site_rerun_instructions.md#2-verify-facility-to-county-linkage).

The environment variables `CLIF_SITE_NAME`, `CLIF_TABLES_PATH`, and
`CLIF_FILE_TYPE` override the corresponding config values. Git ignores
`config.json` so local paths stay local.
