# County-level exposure inputs

- `daymet_county_tmax_2018_2024_conus.parquet` supplies daily maximum temperature in °C.
- `daymet_county_rmax_2018_2024.parquet` supplies daily maximum relative humidity in percent.
- `lghap_pm25_county/lghap_pm25_county_daily_YYYY.parquet` supplies daily
  area-weighted county PM₂.₅ in µg/m³ for 2018–2024. The files are used for
  the Aim 1 sensitivity and the Aim 2 cohort characteristics. They come from
  the [LGHAP CONUS county release v1](https://github.com/petergraffy/environment_transplant_survival/releases/tag/lghap-pm25-county-conus-v1).
  The bundled `SHA256SUMS` records the release checksums.

The workflow joins these inputs by first-ICU hospital county and exposure
date. The files contain county-level environmental data.
