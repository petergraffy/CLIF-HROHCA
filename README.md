# CLIF-HROHCA

Federated CLIF study of heat exposure and out-of-hospital cardiac arrest (OHCA)
among adults admitted to intensive care, 2018–2024.

- **Aim 1** estimates the association between daily hospital-county temperature
  and OHCA ICU admissions. Sites can return aggregate county-day counts or
  fit the models locally and return summaries for the same pooled analysis.
- **Aim 2** estimates the association between preceding-day hospital-county
  temperature and 28-day hospital outcomes and ventilator-free days among
  OHCA ICU admissions. Sites fit models locally and return aggregate results.

**Sites start with the [step-by-step workflow](code/README.md).** The
[site rerun guide](docs/site_rerun_instructions.md) has setup details and the
complete file checklist. Use the same local CLIF 2.1 extract for both aims.
Daymet weather and daily LGHAP PM₂.₅ are bundled.

See the [analysis plan](analysis_plan.md) and
[coordinating-center workflow](code/post_processing/README.md) for analysis
and pooling details.
